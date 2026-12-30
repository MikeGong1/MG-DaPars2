// SPDX-License-Identifier: GPL-2.0-only
#pragma once

#include "fit.hpp"
#include <charconv>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h>
#include <unordered_map>

namespace dapars {
using std::string;
using std::string_view;
using std::runtime_error;

inline int64_t integer(string_view s) {
    int64_t v = 0;
    auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    if (r.ec != std::errc() || r.ptr != s.data() + s.size())
        throw runtime_error("无效整数: " + string(s));
    return v;
}

// 保留 int(float(field))，整数超过 2^53 也必须先按 FP64 舍入。
inline int64_t coverage(string_view s) {
    int64_t v = 0;
    auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    if (r.ec == std::errc() && r.ptr == s.data() + s.size() &&
        v >= -(1LL << 53) && v <= (1LL << 53)) return v;
    string text(s);
    char* tail;
    const double value = std::strtod(text.c_str(), &tail);
    if (tail == text.c_str() || *tail || !(value >= -0x1p63 && value < 0x1p63))
        throw runtime_error("无效覆盖值: " + text);
    return int64_t(value);
}

struct Event {
    string id, locus;
    int64_t start, end;
    bool minus;
    int length() const { return int(end - start); }
};

struct Span {
    int64_t start, end, value;
};

struct Sample {
    Bytes data;
    vector<size_t> offsets;
    static constexpr size_t missing = size_t(-1);

    // 直接按转录方向写覆盖段。前 99 bp 不达标时无需保存其余各段。
    void pack(const Event& event, const vector<Span>& spans, int threshold) {
        const size_t begin = data.size();
        const int n = event.length();
        double head[99];
        Encoder encoder{data};
        int pos = 0;
        auto emit = [&](int count, int64_t value) {
            if (count == 0) return true;
            if (pos < 99) {
                std::fill(head + pos, head + std::min(pos + count, 99), double(value));
                if (pos + count >= 99 && mean(head, 99) < threshold) {
                    offsets.push_back(missing);
                    data.resize(begin);
                    return false;
                }
            }
            encoder.add(count, value);
            pos += count;
            return true;
        };
        auto left = std::upper_bound(spans.begin(), spans.end(), event.start,
                                     [](int64_t x, const Span& s) { return x < s.end; });
        auto right = std::lower_bound(left, spans.end(), event.end,
                                      [](const Span& s, int64_t x) { return s.start < x; });
        while (left != right) {
            const Span& s = event.minus ? *--right : *left++;
            const auto lo = std::max(event.start, s.start);
            const auto hi = std::min(event.end, s.end);
            const int start = int(event.minus ? event.end - hi : lo - event.start);
            if (!emit(start - pos, 0) || !emit(int(hi - lo), s.value)) return;
        }
        if (emit(n - pos, 0)) offsets.push_back(begin);
    }
};

// 切在整行边界。读块末尾的半行留到下一块，同一线程复用缓冲区。
static size_t read_lines(int fd, off_t offset, vector<char>& buf, const string& path) {
    size_t size = 0;
    for (;;) {
        const auto got = ::pread(fd, buf.data() + size, buf.size() - size, offset + size);
        if (got < 0) throw runtime_error("读取中断: " + path);
        if (got == 0) {
            if (!size) return 0;
            buf[size] = '\n';
            return size + 1;
        }
        size += got;
        size_t end = size;
        while (end && buf[end - 1] != '\n') --end;
        if (end) return end;
        if (size == buf.size()) buf.resize(size * 2);
    }
}

// 每块保证以换行结束，可以直接读取连续的十进制字段。
inline int64_t position(const char*& p) {
    const char* start = p;
    uint64_t value = 0;
    while (unsigned(*p - '0') < 10) value = value * 10 + (*p++ - '0');
    if (p == start || *p != '\t' || p - start > 18) throw runtime_error("WIG 坐标无效");
    ++p;
    return int64_t(value);
}

// 人类注释常见的 7 至 9 位坐标。用无对齐要求的读入同时校验两列，
// 按两位、四位、八位合并。分隔符、位数或字符不匹配则逐个字段解析。
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
template<int width>
inline bool pair_digits(const char* p, int64_t& start, int64_t& end) {
    const char* q = p + width + 1;
    if (p[width] != '\t' || q[width] != '\t') return false;
    if (width == 9 && (unsigned(p[8] - '0') >= 10 || unsigned(q[8] - '0') >= 10)) return false;
    auto digits = [](const char* s) {
        uint64_t x;
        std::memcpy(&x, s, 8);
        if (width == 7) x = (x << 8) | '0';
        return x ^ 0x3030303030303030ULL;
    };
    const auto x = digits(p), y = digits(q);
    auto nondigit = [](uint64_t v) { return v | (v + 0x0606060606060606ULL); };
    if ((nondigit(x) | nondigit(y)) & 0xf0f0f0f0f0f0f0f0ULL) return false;
    auto decode = [](uint64_t v, const char* s) {
        v = (v * 10 + (v >> 8)) & 0x00ff00ff00ff00ffULL;
        v = (v * 100 + (v >> 16)) & 0x0000ffff0000ffffULL;
        const uint32_t value = uint32_t(v) * 10000 + uint32_t(v >> 32);
        return width == 9 ? value * 10 + (s[8] - '0') : value;
    };
    start = decode(x, p);
    end = decode(y, q);
    return true;
}
#endif

inline void coordinates(const char*& p, const char* limit, int64_t& start, int64_t& end) {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    if (limit - p >= 20) {
        if (pair_digits<8>(p, start, end)) { p += 18; return; }
        if (pair_digits<9>(p, start, end)) { p += 20; return; }
        if (pair_digits<7>(p, start, end)) { p += 16; return; }
    }
#else
    (void)limit;
#endif
    start = position(p);
    end = position(p);
}

// 8 位区间的起点常与上一行的终点相同。两列还处在同一万位区间时，
// 前四位已校验，只需解析终点的后四位。跨区间或变宽时仍按完整字段读入。
struct Positions {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    uint64_t prior = 0;
    int64_t high = 0;
#endif
    void read(const char*& p, const char* limit, int64_t previous, int64_t& start, int64_t& stop) {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
        if (limit - p >= 18 && p[8] == '\t' && p[17] == '\t') {
            uint64_t a, b;
            std::memcpy(&a, p, 8);
            std::memcpy(&b, p + 9, 8);
            if (prior && a == prior && uint32_t(b) == uint32_t(a)) {
                const uint32_t v = uint32_t(b >> 32) ^ 0x30303030u;
                if ((v | (v + 0x06060606u)) & 0xf0f0f0f0u) throw runtime_error("WIG 坐标无效");
                const auto pairs = (v * 10 + (v >> 8)) & 0x00ff00ffu;
                start = previous;
                stop = high + (pairs & 255) * 100 + (pairs >> 16);
                prior = b;
                p += 18;
                return;
            }
        }
        const char* begin = p;
        coordinates(p, limit, start, stop);
        prior = 0;
        if (p - begin == 18 && begin[8] == '\t') {
            std::memcpy(&prior, begin + 9, 8);
            high = stop / 10000 * 10000;
        }
#else
        (void)previous;
        coordinates(p, limit, start, stop);
#endif
    }
};

inline int64_t depth_field(const char*& p, const char* limit) {
    if (limit - p >= 4) {
        const unsigned a = p[0] - '0', b = p[1] - '0', c = p[2] - '0';
        if (a < 10 && b < 10) {
            const unsigned v = a * 10 + b;
            if (p[2] == '\n') { p += 3; return v; }
            if (c < 10 && p[3] == '\n') { p += 4; return v * 10 + c; }
        }
    }
    const char* start = p;
    uint64_t value = 0;
    while (unsigned(*p - '0') < 10) value = value * 10 + (*p++ - '0');
    if (p != start && *p == '\n' && p - start <= 15) {
        ++p;
        return int64_t(value);
    }
    while (*p != '\n') ++p;
    string_view fields(start, p - start);
    ++p;
    if (!fields.empty() && fields.back() == '\r') fields.remove_suffix(1);
    return coverage(fields.substr(fields.rfind('\t') + 1));
}

// 只记第一次出现的字节位置，保证与原脚本只读第一个连续染色体区段相同。
struct ChromIndex {
    std::unordered_map<string, off_t> first_line;
    off_t scanned = 0;
};

// 跨过批边界的一行留给下一批重新裁剪。
struct Cursor {
    off_t offset = 0;
    int64_t previous = 0;
    int fd = -1;
    bool seen = false, done = false;

    ChromIndex* directory = nullptr;

    void resume(ChromIndex& known, const string& name) {
        directory = &known;
        const auto it = directory->first_line.find(name);
        offset = it == directory->first_line.end() ? directory->scanned : it->second;
    }

    Cursor() = default;
    Cursor(const Cursor&) = delete;
    ~Cursor() { close_file(); }
    void close_file() {
        if (fd >= 0) ::close(fd);
        fd = -1;
    }

    void read(const string& path, const string& chrom, const vector<Event*>& batch,
              Sample& sample, int threshold, int64_t batch_end, bool final) {
        size_t index = 0;
        thread_local vector<Span> spans;
        spans.clear();
        sample.offsets.reserve(batch.size());
        auto flush = [&](int64_t start) {
            while (index < batch.size() && batch[index]->end <= start)
                sample.pack(*batch[index++], spans, threshold);
            if (index == batch.size() || batch[index]->start >= previous) spans.clear();
        };
        if (done) {
            flush(batch_end);
            return;
        }
        if (fd < 0) fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0) throw runtime_error("无法读取 " + path);
        const auto chr = chrom + '\t';
        // 染色体名和制表符不超过八字节时，按同一个掩码核对每行。
        uint64_t prefix = 0, mask = 0;
        if (chr.size() <= 8) {
            std::memcpy(&prefix, chr.data(), chr.size());
            std::memset(&mask, 255, chr.size());
        }
        auto matches = [&](const char* p, size_t available) {
            if (mask && available >= 8) {
                uint64_t word;
                std::memcpy(&word, p, 8);
                return (word & mask) == prefix;
            }
            return available >= chr.size() && std::memcmp(p, chr.data(), chr.size()) == 0;
        };
        // 跨批时要回到边界行。只在连续读取大文件时扩大块，避免反复超读。
        constexpr size_t block = 64 << 10;
#if defined(__APPLE__)
        constexpr size_t sequential = 256 << 10;
#else
        constexpr size_t sequential = 1 << 20;
#endif
        thread_local vector<char> buf(block);
        if (!final) buf.resize(block);
        Positions positions;
        while (!done) {
            const auto length = read_lines(fd, offset, buf, path);
            if (length == 0) break;
            const char* p = buf.data();
            const char* limit = p + length;
            string_view skipped;
            while (p < limit) {
                if (*p == '#' || *p == 't') {
                    while (*p++ != '\n') {}
                    continue;
                }
                if (!matches(p, limit - p)) {
                    if (seen) {
                        if (directory)
                            directory->scanned = std::max(directory->scanned, offset + (p - buf.data()));
                        done = true;
                        break;
                    }
                    const char* next = static_cast<const char*>(std::memchr(p, '\n', limit - p)) + 1;
                    if (directory && (skipped.empty() || size_t(next - p) < skipped.size() ||
                                      std::memcmp(p, skipped.data(), skipped.size()) != 0)) {
                        const string_view row(p, next - p);
                        const auto tab = row.find('\t');
                        if (tab != string_view::npos) {
                            skipped = row.substr(0, tab + 1);
                            directory->first_line.emplace(string(row.substr(0, tab)), offset + (p - buf.data()));
                        }
                    }
                    p = next;
                    continue;
                }
                if (!seen && directory)
                    directory->first_line.emplace(chrom, offset + (p - buf.data()));
                seen = true;
                const char* line = p;
                p += chr.size();
                int64_t start, stop;
                positions.read(p, limit, previous, start, stop);
                start = std::max(previous, start);
                if (stop < start) throw runtime_error("WIG 终点未排序: " + path);
                if (index < batch.size() && batch[index]->end <= start) flush(start);
                const auto value = depth_field(p, limit);
                if (value && start < stop && index < batch.size() && batch[index]->start < stop)
                    spans.push_back({start, stop, value});
                if (!final && stop > batch_end) {
                    offset += line - buf.data();
                    flush(batch_end);
                    return;
                }
                previous = stop;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
                // 连续八位坐标共享上行终点和当前事件边界。只有整行已核对、
                // 两列高四位相同且深度为两三位整数时才前移，否则从行首照常读取。
                if (mask && positions.prior && index < batch.size()) {
                    const int64_t lo = batch[index]->start;
                    const int64_t until = final ? batch[index]->end : std::min(batch[index]->end, batch_end);
                    while (limit - p >= ptrdiff_t(chr.size() + 22)) {
                        const char* f = p + chr.size();
                        uint64_t tag, a, b;
                        std::memcpy(&tag, p, 8);
                        std::memcpy(&a, f, 8);
                        std::memcpy(&b, f + 9, 8);
                        const uint32_t v = uint32_t(b >> 32) ^ 0x30303030u;
                        // 合并三次精确比较，避免按每个字段分别跳转。
                        const auto changed = (a ^ positions.prior) | uint32_t(a ^ b) | ((tag & mask) ^ prefix);
                        if (changed || f[8] != '\t' || f[17] != '\t' ||
                            ((v | (v + 0x06060606u)) & 0xf0f0f0f0u)) break;
                        const auto pairs = (v * 10 + (v >> 8)) & 0x00ff00ffu;
                        const int64_t next = positions.high + (pairs & 255) * 100 + (pairs >> 16);
                        if (next > until || next < previous) break;
                        const unsigned x = f[18] - '0', y = f[19] - '0', z = f[20] - '0';
                        if (x >= 10 || y >= 10 || f[20 + (z < 10)] != '\n') break;
                        const unsigned value = x * 10 + y;
                        const unsigned depth = z < 10 ? value * 10 + z : value;
                        p = f + 21 + (z < 10);
                        if (depth && next > previous && next > lo) spans.push_back({previous, next, depth});
                        positions.prior = b;
                        previous = next;
                    }
                }
#endif
            }
            if (!done) {
                offset += length;
                if (final && length >= block / 2 && buf.size() < sequential) buf.resize(sequential);
            }
        }
        if (!seen) throw runtime_error("WIG 无目标染色体 " + chrom + ": " + path);
        if (directory && !done) directory->scanned = std::max(directory->scanned, offset);
        flush(batch_end);
        done = true;
        close_file();
    }
};
} // namespace dapars
