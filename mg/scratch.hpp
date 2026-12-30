// SPDX-License-Identifier: GPL-2.0-only
#pragma once

#include "wig.hpp"
#include <cstdio>
#include <memory>
#include <mutex>

namespace dapars {
struct Batch {
    size_t begin;
    vector<Event*> events;
    int64_t right = 0;
};

// 共享盘只顺序读一次。在节点本地按事件批次转置已压缩覆盖，
// 每个批次是匿名文件。进程关闭描述符即释放空间，不创建有名字的样本副本。
class Scratch {
    using File = std::unique_ptr<FILE, decltype(&std::fclose)>;
    vector<File> files;
    std::mutex writer;

    void write(FILE* f, const void* p, size_t bytes) {
        if (bytes && std::fwrite(p, 1, bytes, f) != bytes)
            throw runtime_error("本地临时空间写入失败");
        total += bytes;
    }

    static void read(FILE* f, void* p, size_t bytes) {
        if (bytes && std::fread(p, 1, bytes, f) != bytes)
            throw runtime_error("本地临时空间读取不完整");
    }

public:
    uint64_t total = 0;

    Scratch(const string& dir, size_t count) {
#ifdef O_TMPFILE
        for (size_t i = 0; i < count; ++i) {
            const int fd = ::open(dir.c_str(), O_TMPFILE | O_EXCL | O_RDWR, 0600);
            if (fd < 0) throw runtime_error("无法在指定目录分配匿名文件，请核对 O_TMPFILE 支持、权限与描述符上限");
            FILE* f = ::fdopen(fd, "w+b");
            if (!f) {
                ::close(fd);
                throw runtime_error("无法打开临时文件流");
            }
            files.emplace_back(f, std::fclose);
        }
#else
        (void)dir;
        (void)count;
        throw runtime_error("--scratch-dir 要求支持 O_TMPFILE 的 Linux 文件系统");
#endif
    }

    void store(size_t id, Sample& sample, const vector<Batch>& batches) {
        std::lock_guard<std::mutex> lock(writer);
        size_t end = sample.data.size();
        // 后一批的第一个非缺失偏移就是本批末端。全缺失批次不写覆盖字节。
        for (size_t b = batches.size(); b-- > 0;) {
            auto* offsets = sample.offsets.data() + batches[b].begin;
            const size_t count = batches[b].events.size();
            size_t begin = end;
            for (size_t j = 0; j < count; ++j) {
                if (offsets[j] == Sample::missing) continue;
                if (begin == end) begin = offsets[j];
                offsets[j] -= begin;
            }
            const size_t header[] = {id, end - begin};
            auto* f = files[b].get();
            write(f, header, sizeof(header));
            write(f, offsets, count * sizeof(size_t));
            if (end > begin) write(f, sample.data.data() + begin, end - begin);
            end = begin;
        }
    }

    void load(size_t b, vector<Sample>& samples, size_t count) {
        auto* f = files[b].get();
        if (::fseeko(f, 0, SEEK_SET)) throw runtime_error("临时文件回读定位失败");
        for (size_t i = 0; i < samples.size(); ++i) {
            size_t header[2];
            read(f, header, sizeof(header));
            auto& s = samples.at(header[0]);
            s.offsets.resize(count);
            s.data.resize(header[1]);
            read(f, s.offsets.data(), count * sizeof(size_t));
            read(f, s.data.data(), s.data.size());
        }
        files[b].reset();
    }
};
} // namespace dapars
