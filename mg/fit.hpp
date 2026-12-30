// SPDX-License-Identifier: GPL-2.0-only
// 兼容版 DaPars2 的逐样本估计与断点搜索。所有产生结果的运算均用 FP64。
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <future>
#include <limits>
#include <vector>

namespace dapars {
using std::vector;

// 样本和事件各自独立，单线程直接执行。所有异步异常都由调用者接收。
template<class F>
static void parallel(size_t count, int threads, F task) {
    if (threads == 1 || count < 2) {
        for (size_t i = 0; i < count; ++i) task(i);
        return;
    }
    std::atomic<size_t> next{0};
    vector<std::future<void>> workers;
    for (size_t i = 0; i < std::min(size_t(threads), count); ++i) {
        workers.emplace_back(std::async(std::launch::async, [&] {
            for (size_t j; (j = next.fetch_add(1, std::memory_order_relaxed)) < count;) task(j);
        }));
    }
    std::exception_ptr failed;
    for (auto& w : workers) {
        try { w.get(); }
        catch (...) { if (!failed) failed = std::current_exception(); }
    }
    if (failed) std::rethrow_exception(failed);
}

// NumPy 1.21.6，连续 float64，加法归约的顺序会影响首个最小值。
inline double pair_sum(const double* x, int n) {
    if (n < 8) {
        double s = -0.0;
        for (int i = 0; i < n; ++i) s += x[i];
        return s;
    }
    if (n > 128) {
        const int mid = (n / 16) * 8;
        return pair_sum(x, mid) + pair_sum(x + mid, n - mid);
    }
    double a[8];
    std::copy_n(x, 8, a);
    int i = 8;
    for (; i <= n - 8; i += 8)
        for (int j = 0; j < 8; ++j) a[j] += x[i + j];
    double s = ((a[0] + a[1]) + (a[2] + a[3])) +
               ((a[4] + a[5]) + (a[6] + a[7]));
    for (; i < n; ++i) s += x[i];
    return s;
}

inline double mean(const double* x, int n) {
    double sum = 0;
    for (int i = 0; i < n; i += 8192)
        sum += pair_sum(x + i, std::min(n - i, 8192));
    return sum / n;
}

struct Estimate {
    double loss, distal, proximal;
};

inline Estimate estimate(const double* x, int n, int k, double* res) {
    const double a = mean(x + k, n - k);
    for (int j = 0; j < k; ++j) res[j] = x[j] - a;
    double b = mean(res, k);
    if (b < 0) b = 0;
    for (int j = 0; j < k; ++j) {
        const double delta = res[j] - b;
        res[j] = delta * delta;
    }
    for (int j = k; j < n; ++j) {
        const double delta = x[j] - a;
        res[j] = delta * delta;
    }
    return {mean(res, n), a, b};
}

// 连续的 (段长, 原始整数深度) 变长编码。一个样本的一批事件共用一块存储。
using Bytes = vector<unsigned char>;
inline void put(Bytes& data, uint64_t v) {
    while (v >= 128) {
        data.push_back(static_cast<unsigned char>(v | 128));
        v >>= 7;
    }
    data.push_back(static_cast<unsigned char>(v));
}

inline uint64_t get(const unsigned char*& p) {
    uint64_t v = *p++;
    if (v < 128) return v;
    v &= 127;
    for (int shift = 7;; shift += 7) {
        const unsigned char c = *p++;
        v |= uint64_t(c & 127) << shift;
        if (c < 128) return v;
    }
}

// 每个段长对应一组深度差。单碱基段最多，给它留出更宽的差值范围。
// 第一字节为零时，后续两个变长整数给出完整段长和深度。
struct CodeTable {
    struct Encode { unsigned char half, base; };
    struct Decode { unsigned char count; signed char delta; };
    Encode pack[17]{};
    Decode expand[256]{};

    constexpr CodeTable() {
        // 下标为段长，254 个短码的分配只影响存储大小，超出范围的值无损写入。
        constexpr int radius[] = {0, 64, 16, 8, 6, 4, 3, 3, 3, 2, 2, 2, 2, 1, 1, 1, 1};
        int code = 1;
        for (int length = 1; length <= 16; ++length) {
            const int r = radius[length];
            pack[length] = {static_cast<unsigned char>(r), static_cast<unsigned char>(code)};
            for (int d = -r; d <= r; ++d)
                expand[code++] = {static_cast<unsigned char>(length), static_cast<signed char>(d)};
        }
    }
};
inline constexpr CodeTable codes{};

struct Encoder {
    Bytes& data;
    uint64_t previous = 0;
    void add(int count, uint64_t value) {
        const uint64_t delta = value - previous;
        previous = value;
        if (count <= 16) {
            const auto range = codes.pack[count];
            const uint64_t offset = delta + range.half;
            if (offset <= 2u * range.half) {
                data.push_back(range.base + offset);
                return;
            }
        }
        data.push_back(0);
        put(data, count);
        put(data, value);
    }
};

struct Decoder {
    const unsigned char* p;
    uint64_t depth = 0;
    int next() {
        const int code = *p++;
        if (code) {
            const auto entry = codes.expand[code];
            depth += entry.delta;
            return entry.count;
        }
        const int count = int(get(p));
        depth = get(p);
        return count;
    }
};

struct Row {
    const unsigned char* runs;
    double weight;
    int sample;
};

struct Fit {
    int point = -1;
    int evaluated = 0;
    double loss = std::numeric_limits<double>::infinity();
    vector<double> distal, proximal;
};

constexpr int first = 150;
inline int last(int n) { return n - int(n * 0.05); }

// 当每个样本各自为常数时，实数增益全为零。远段的浮点归约仍可能
// 使不同断点的损失有别。先复用相同长度的和，再按残差自身的尺度定界。
inline void constant_loss(const Row* begin, const Row* finish, int n, vector<double>& loss) {
    const int end = last(n);
    const int limit = std::min(n, 8192);
    vector<double> sums(limit + 1), chunks(n / 8192 + 1);
    for (const Row* row = begin; row != finish; ++row) {
        Decoder runs{row->runs};
        runs.next();
        const double x = double(int64_t(runs.depth)) / row->weight;
        // 叶块内八条累加链完全相等。余下不足八项仍须逐项相加。
        double lane = 0;
        for (int i = 1; i <= 128; ++i) {
            if (i % 8 == 0) {
                lane += x;
                sums[i] = 8 * lane;
            } else sums[i] = sums[i - 1] + x;
        }
        for (int i = 129; i <= limit; ++i) {
            const int mid = (i / 16) * 8;
            sums[i] = sums[mid] + sums[i - mid];
        }
        for (size_t i = 1; i < chunks.size(); ++i) chunks[i] = chunks[i - 1] + sums[8192];
        for (int k = first; k <= end; ++k) {
            const int d = n - k;
            const double a = (chunks[d / 8192] + sums[d % 8192]) / d;
            const double r = x - a;
            loss[k] += r * r * (r < 0 ? n : d);
        }
    }
}

struct Scores {
    vector<double> pos, neg;
    double scale = 0;
};

// 以全段方差为共同项，计算每个断点能减少的误差。近段丰度截零时
// 公共预测值仍是远段均值，增益非正。只有分数区间严格分离时才能省去精算。
inline void gain(const Row* begin, const Row* finish, int n, Scores& s) {
    const int end = last(n);
    // 每段先写四项，多写的至多三项由下一段覆盖，末段留有额外空间。
    vector<double> prefix(size_t(n) + 4);
    s.neg.resize(end + 1);
    auto& pos = s.pos;
    auto& neg = s.neg;
    auto& scale = s.scale;
    const double nn = double(n) * n;
    for (const Row* row = begin; row != finish; ++row) {
        Decoder runs{row->runs};
        double total = 0, peak = 0;
        for (int i = 0; i < n;) {
            const int count = runs.next();
            const double v = double(int64_t(runs.depth));
            for (int j = 1; j <= 4; ++j) prefix[i + j] = total + j * v;
            for (int j = 5; j <= count; ++j) prefix[i + j] = total + j * v;
            i += count;
            total += count * v;
            peak = std::max(peak, std::abs(v));
        }
        // 需保证 N*A 和 k*S 在 FP64 的精确整数范围内。否则所有断点都须精算。
        if (peak * nn > 0x1p52) {
            scale = std::numeric_limits<double>::infinity();
            break;
        }
        const double inv = 1 / row->weight;
        scale += (peak * inv) * (peak * inv);
        for (int k = first; k <= end; ++k) {
            const double u = (n * prefix[k] - k * total) * inv;
            const double square = u * u;
            pos[k] += u >= 0 ? square : 0;
            neg[k] += u < 0 ? square : 0;
        }
    }
}

// 只在整批仅有一个事件时按样本分段。各组的增益仅用于排除不可能胜出的点，
// 最优点的实际估计和误差始终按单线程的样本顺序归约。
inline vector<int> contenders(const vector<Row>& rows, int n, int threads = 1) {
    const int end = last(n);
    const bool flat = std::all_of(rows.begin(), rows.end(),
                                  [n](const Row& r) { return Decoder{r.runs}.next() == n; });
    const size_t groups = std::min(size_t(threads), rows.size());
    vector<Scores> partial(groups);
    parallel(groups, threads, [&](size_t j) {
        const Row* begin = rows.data() + rows.size() * j / groups;
        const Row* finish = rows.data() + rows.size() * (j + 1) / groups;
        partial[j].pos.resize(end + 1);
        if (flat) constant_loss(begin, finish, n, partial[j].pos);
        else gain(begin, finish, n, partial[j]);
    });
    auto& pos = partial[0].pos;
    auto& neg = partial[0].neg;
    double scale = partial[0].scale;
    for (size_t j = 1; j < groups; ++j) {
        for (int k = first; k <= end; ++k) pos[k] += partial[j].pos[k];
        if (!flat)
            for (int k = first; k <= end; ++k) neg[k] += partial[j].neg[k];
        scale += partial[j].scale;
    }
    if (flat) {
        const auto& loss = pos;
        const double low = *std::min_element(loss.begin() + first, loss.end());
        const double width = 16.0 * (40.0 + n / 8192 + rows.size()) * std::numeric_limits<double>::epsilon();
        vector<int> points;
        for (int k = first; k <= end; ++k)
            if (loss[k] <= low * (1 + width)) points.push_back(k);
        return points;
    }
    const double nn = double(n) * n;
    for (int k = first; k <= end; ++k) {
        const double d = n - k;
        pos[k] = (pos[k] / k - neg[k] / d) / (nn * d);
    }
    const double high = *std::max_element(pos.begin() + first, pos.end());
    // 保守包络包含原式分块归约、增益计算和样本累加的舍入，推导见 README。
    const double depth = 40 + n / 8192 + rows.size() / 8192;
    const double radius = std::numeric_limits<double>::epsilon() *
                          (1024 * depth + 16.0 * rows.size()) * scale;
    vector<int> selected;
    for (int k = first; k <= end; ++k)
        if (high - pos[k] <= 2 * radius) selected.push_back(k);
    return selected;
}

// x 后需要至少三个可写位置。调用方把尚未使用的残差工作区紧接在 x 之后。
inline void expand(const Row& row, double* x, int n) {
    Decoder runs{row.runs};
    for (int i = 0; i < n;) {
        const int count = runs.next();
        const double v = double(int64_t(runs.depth)) / row.weight;
        std::fill_n(x + i, 4, v);
        if (count > 4) std::fill_n(x + i + 4, count - 4, v);
        i += count;
    }
}

// 每次只展开一行，复用同一工作区。误差沿样本轴按原顺序归约。
inline Fit fit(const vector<Row>& rows, int n, const vector<int>& points, int threads = 1) {
    const int m = int(rows.size());
    Fit best;
    vector<double> errors(m), a(m), b(m);
    const int groups = points.size() == 1 ? std::min(threads, m) : 1;
    vector<vector<double>> work(groups);
    for (int k : points) {
        parallel(groups, groups, [&](size_t j) {
            work[j].resize(size_t(n) * 2);
            double* x = work[j].data();
            for (size_t i = j*m/groups; i < (j+1)*m/groups; ++i) {
                expand(rows[i], x, n);
                const auto t = estimate(x, n, k, x + n);
                errors[i] = t.loss;
                a[i] = t.distal;
                b[i] = t.proximal;
            }
        });
        const double loss = mean(errors.data(), m);
        ++best.evaluated;
        if (loss < best.loss) {
            best.loss = loss;
            best.point = k;
            best.distal = a;
            best.proximal = b;
            if (loss == 0) break;
        }
    }
    return best;
}
} // namespace dapars
