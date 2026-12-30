// SPDX-License-Identifier: GPL-2.0-only
// 2026-12-27　按 兼容版的多样本、多染色体入口重新实现。
#include "scratch.hpp"
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <unordered_map>

namespace fs = std::filesystem;
using namespace dapars;
using Clock = std::chrono::steady_clock;

static std::ifstream open_text(const string& path) {
    std::ifstream in(path);
    if (!in) throw runtime_error("无法打开 " + path);
    in.exceptions(std::ios::badbit);
    return in;
}

static vector<string> split(const string& s, char sep) {
    std::istringstream in(s);
    vector<string> fields;
    for (string field; std::getline(in, field, sep);) fields.push_back(field);
    return fields;
}

static void trim_right(string& line) {
    line.erase(line.find_last_not_of(" \t\r\n") + 1);
}

struct Config {
    string annotation, folder, name, header;
    int threads = 1, threshold = 1;
    vector<string> files;
    vector<double> weights;

    Config(const string& path, const fs::path& source) {
        auto in = open_text(path);
        std::unordered_map<string, string> cfg;
        for (string line; std::getline(in, line);) {
            trim_right(line);
            const auto eq = line.find('=');
            if (line.empty() || line.front() == '#' || eq == string::npos) continue;
            cfg[line.substr(0, eq)] = line.substr(eq + 1);
        }
        for (const char* key : {"Annotated_3UTR", "Output_directory", "Output_result_file",
                                "Aligned_Wig_files", "sequencing_depth_file"})
            if (cfg[key].empty()) throw runtime_error(string("缺少配置 ") + key);
        annotation = cfg["Annotated_3UTR"];
        folder = cfg["Output_directory"];
        folder.erase(folder.find_last_not_of('/') + 1);
        name = cfg["Output_result_file"];
        if (cfg.count("Num_Threads")) threads = std::stoi(cfg.at("Num_Threads"));
        if (cfg.count("Coverage_threshold")) threshold = std::stoi(cfg.at("Coverage_threshold"));
        if (threads < 1) throw runtime_error("Num_Threads 必须为正数");
        files = split(cfg["Aligned_Wig_files"], ',');
        if (files.empty() || files.size() > INT32_MAX) throw runtime_error("样本列数无效");
        header = "Gene\tfit_value\tPredicted_Proximal_APA\tLoci";
        std::unordered_map<string, string> staged;
        for (auto& file : files) {
            header += "\t" + file.substr(0, file.rfind('.')) + "_PDUI";
            if (!source.empty()) {
                const auto target = (source / fs::path(file).filename()).string();
                if (staged.emplace(target, file).first->second != file)
                    throw runtime_error("--wig-dir 无法区分同名 WIG: " + target);
                file = target;
            }
        }
        auto depths = open_text(cfg["sequencing_depth_file"]);
        for (string line; std::getline(depths, line);) {
            trim_right(line);
            weights.push_back(double(integer(line.substr(line.rfind('\t') + 1))));
        }
        if (weights.size() != files.size()) throw runtime_error("测序深度与样本数不符");
        const double avg = mean(weights.data(), int(weights.size()));
        for (auto& w : weights) {
            if (w <= 0) throw runtime_error("测序深度必须为正数");
            w /= avg;
        }
    }
};

static vector<Event> annotate(const string& path, const string& chrom) {
    auto in = open_text(path);
    vector<Event> events;
    std::unordered_map<string, size_t> indices;
    for (string line; std::getline(in, line);) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.compare(0, line.find('\t'), chrom) != 0) continue;
        const auto f = split(line, '\t');
        if (f.size() < 5 || (f.back() != "+" && f.back() != "-"))
            throw runtime_error("注释缺列或链方向无效");
        const bool minus = f.back() == "-";
        auto a = integer(f[1]), b = integer(f[2]);
        if (a < 0 || b < a || b - a > INT32_MAX) throw runtime_error("注释坐标无效");
        const auto shift = int64_t(std::nearbyint((b - a) * 0.2));
        a += 1 + (minus ? shift : 0);
        b -= 1 + (minus ? 0 : shift);
        if (b - a <= 50) continue;
        // 字典重复键保留首次插入位置，内容由最后一条合格记录覆盖。
        const auto index = indices.emplace(f[3], events.size());
        if (index.second) events.emplace_back();
        events[index.first->second] = {f[3], chrom + ":" + f[1] + "-" + f[2], a, b, minus};
    }
    return events;
}

struct Result {
    string line;
    size_t passed = 0;
    int evaluated = 0;
};

static void calculate(const Config& cfg, const Event& event, const vector<Sample>& samples,
                      size_t slot, int threads, Result& result) {
    vector<Row> rows;
    rows.reserve(samples.size());
    for (size_t i = 0; i < samples.size(); ++i) {
        const auto offset = samples[i].offsets[slot];
        if (offset != Sample::missing)
            rows.push_back({samples[i].data.data() + offset, cfg.weights[i], int(i)});
    }
    result.passed = rows.size();
    if (2 * rows.size() < samples.size()) return;
    const int n = event.length();
    const auto best = fit(rows, n, contenders(rows, n, threads), threads);
    result.evaluated = best.evaluated;
    const auto point = event.minus ? event.end - best.point : event.start + best.point;
    char buffer[128];
    std::snprintf(buffer, sizeof(buffer), "%.1f", best.loss);
    string& line = result.line;
    line = event.id + "\t" + buffer + "\t" + std::to_string(point) + "\t" + event.locus;
    line.reserve(line.size() + 5 * samples.size());
    size_t j = 0;
    for (size_t i = 0; i < samples.size(); ++i) {
        if (j == rows.size() || rows[j].sample != int(i)) {
            line += "\tNA";
            continue;
        }
        const double a = best.distal[j], b = best.proximal[j];
        if (a + b == 0) throw runtime_error("PDUI 分母为零: " + event.id);
        std::snprintf(buffer, sizeof(buffer), "\t%.2f", a / (a + b));
        line += buffer;
        ++j;
    }
}

static void run(const Config& cfg, const string& chrom, size_t batch_cells, std::ofstream& audit,
                vector<ChromIndex>& locations, const string& scratch_dir) {
    auto events = annotate(cfg.annotation, chrom);
    vector<Event*> targets;
    for (auto& event : events)
        if (last(event.length()) > first) targets.push_back(&event);
    std::sort(targets.begin(), targets.end(),
              [](const Event* a, const Event* b) { return a->start < b->start; });

    const size_t count = cfg.files.size();
    vector<Cursor> cursors(count);
    for (size_t i = 0; i < locations.size(); ++i) cursors[i].resume(locations[i], chrom);
    // 给标准流、输出和并发读者保留描述符。其余样本按字节偏移重新打开。
    const long persistent = std::max(0L, ::sysconf(_SC_OPEN_MAX) - cfg.threads - 16);
    vector<Result> results(events.size());
    double load_seconds = 0, fit_seconds = 0;
    // 直接分批时不能截断重叠事件。暂存时先为每个样本完整读一次，
    // 覆盖按事件独立编码，因此重叠事件也可以分批回读。
    vector<Batch> batches;
    for (size_t begin = 0; begin < targets.size();) {
        Batch part{begin, {}};
        size_t bases = 0;
        while (begin < targets.size()) {
            Event* e = targets[begin];
            if (bases + e->length() > batch_cells / count && !part.events.empty() &&
                (!scratch_dir.empty() || e->start >= part.right))
                break;
            part.events.push_back(e);
            bases += e->length();
            part.right = std::max(part.right, e->end);
            ++begin;
        }
        batches.push_back(std::move(part));
    }
    std::unique_ptr<Scratch> scratch;
    if (!scratch_dir.empty() && batches.size() > 1) {
        const auto start = Clock::now();
        scratch = std::make_unique<Scratch>(scratch_dir, batches.size());
        parallel(count, cfg.threads, [&](size_t i) {
            thread_local Sample sample;
            sample.data.clear();
            sample.offsets.clear();
            // 独立暂存的末批可能嵌在前一批内，末批右端不能用作所有事件的终点。
            cursors[i].read(cfg.files[i], chrom, targets, sample, cfg.threshold, INT64_MAX, true);
            scratch->store(i, sample, batches);
        });
        load_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    }
    for (size_t b = 0; b < batches.size(); ++b) {
        const auto& batch = batches[b].events;
        const auto t0 = Clock::now();
        vector<Sample> samples(count);
        if (scratch) {
            scratch->load(b, samples, batch.size());
        } else {
            parallel(count, cfg.threads, [&](size_t i) {
                cursors[i].read(cfg.files[i], chrom, batch, samples[i], cfg.threshold, batches[b].right,
                                b + 1 == batches.size());
                if (i >= size_t(persistent)) cursors[i].close_file();
            });
        }
        const auto t1 = Clock::now();
        parallel(batch.size(), cfg.threads, [&](size_t j) {
            calculate(cfg, *batch[j], samples, j, batch.size() == 1 ? cfg.threads : 1,
                      results[batch[j] - events.data()]);
        });
        load_seconds += std::chrono::duration<double>(t1 - t0).count();
        fit_seconds += std::chrono::duration<double>(Clock::now() - t1).count();
    }
    const fs::path folder = cfg.folder + "_" + chrom;
    fs::create_directories(folder);
    const auto path = folder / (cfg.name + "_result_temp." + chrom + ".txt");
    const auto temp = path.string() + ".partial";
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(temp);
    out << cfg.header << '\n';
    size_t reported = 0, points = 0, exact = 0, cells = 0;
    for (size_t i = 0; i < events.size(); ++i) {
        const auto& result = results[i];
        if (audit.is_open()) {
            const auto& e = events[i];
            audit << chrom << '\t' << e.id << '\t' << e.length() << '\t'
                  << (last(e.length()) > first ? std::to_string(result.passed) : "NA")
                  << '\t' << result.evaluated << '\n';
        }
        if (result.line.empty()) continue;
        out << result.line << '\n';
        ++reported;
        const size_t k = last(events[i].length()) - first + 1;
        cells += k * result.passed;
        points += k;
        exact += result.evaluated;
    }
    out.close();
    fs::rename(temp, path);
    std::cerr << chrom << " samples=" << count << " events=" << events.size()
              << " short=" << events.size() - targets.size()
              << " below_coverage=" << targets.size() - reported << " reported=" << reported
              << " candidates=" << points << " exact=" << exact << " pairs=" << cells
              << " batches=" << batches.size() << " scratch_bytes=" << (scratch ? scratch->total : 0)
              << " load_s=" << load_seconds << " fit_s=" << fit_seconds << '\n';
}

int main(int argc, char** argv) {
    try {
        if (argc < 3 || argc % 2 != 1) {
            std::cerr << "Usage: dapars2 CONFIG CHROM_LIST [--wig-dir DIR] [--batch-cells N|all] [--audit FILE] [--scratch-dir DIR]\n";
            return 2;
        }
        fs::path source, audit_path;
        string scratch_dir;
        int64_t batch_cells = 64LL << 20;
        for (int i = 3; i < argc; i += 2) {
            const string key = argv[i];
            if (key == "--wig-dir") source = argv[i + 1];
            else if (key == "--batch-cells") {
                batch_cells = string_view(argv[i + 1]) == "all" ?
                              std::numeric_limits<int64_t>::max() : integer(argv[i + 1]);
            }
            else if (key == "--audit") audit_path = argv[i + 1];
            else if (key == "--scratch-dir") scratch_dir = argv[i + 1];
            else throw runtime_error("未知选项 " + key);
        }
        if (batch_cells <= 0) throw runtime_error("--batch-cells 必须为正数");
        const Config cfg(argv[1], source);
        auto in = open_text(argv[2]);
        std::ofstream audit;
        if (!audit_path.empty()) {
            audit.exceptions(std::ios::badbit | std::ios::failbit);
            audit.open(audit_path);
            audit << "chrom\tGene\tlength\tcovered\texact_points\n";
        }
        vector<string> chroms;
        for (string chrom; std::getline(in, chrom);) {
            trim_right(chrom);
            chrom.erase(0, chrom.find_first_not_of(" \t"));
            chroms.push_back(chrom);
        }
        vector<ChromIndex> locations(chroms.size() > 1 ? cfg.files.size() : 0);
        for (const auto& chrom : chroms) run(cfg, chrom, batch_cells, audit, locations, scratch_dir);
        if (audit.is_open()) audit.close();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "DaPars2: " << e.what() << '\n';
        return 1;
    }
}
