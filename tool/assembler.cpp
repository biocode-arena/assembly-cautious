// cautious - a small, self-contained metagenome assembler.
//
// The implementation deliberately keeps the graph conservative: exact
// canonical k-mers are counted, singleton observations are discarded, and
// maximal non-branching paths are emitted.  There are no reference-dependent
// data or external assembly dependencies in this file.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <zlib.h>

namespace fs = std::filesystem;

namespace {

constexpr int K = 55;
constexpr uint32_t BAD_ID = std::numeric_limits<uint32_t>::max();

struct Key {
    uint64_t lo = 0;
    uint64_t hi = 0;
};

inline bool operator==(const Key& a, const Key& b) {
    return a.lo == b.lo && a.hi == b.hi;
}

inline bool operator!=(const Key& a, const Key& b) {
    return !(a == b);
}

// The packed k-mer is right aligned: the final base occupies the low two
// bits.  K is less than 64, but the 110 bits needed for a 55-mer are kept in
// two words so the graph is collision-free.
Key g_mask;
int g_top_shift;

inline Key mask_key(Key x) {
    x.hi &= g_mask.hi;
    return x;
}

inline Key shl2(Key x) {
    return mask_key(Key{x.lo << 2, (x.hi << 2) | (x.lo >> 62)});
}

inline Key shr2(Key x) {
    return Key{(x.lo >> 2) | (x.hi << 62), x.hi >> 2};
}

inline Key top_base(unsigned b) {
    Key x;
    if (g_top_shift < 64) {
        x.lo = static_cast<uint64_t>(b) << g_top_shift;
    } else {
        x.hi = static_cast<uint64_t>(b) << (g_top_shift - 64);
    }
    return x;
}

inline unsigned low_base(Key x) {
    return static_cast<unsigned>(x.lo & 3ULL);
}

inline unsigned complement_base(unsigned b) {
    return 3U - b;
}

Key reverse_complement(Key x) {
    Key out;
    for (int i = 0; i < K; ++i) {
        unsigned b = complement_base(low_base(x));
        out = shl2(out);
        out.lo |= b;
        x = shr2(x);
    }
    return out;
}

inline Key canonical(Key a, Key b) {
    if (a.hi < b.hi || (a.hi == b.hi && a.lo <= b.lo)) return a;
    return b;
}

inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline uint64_t key_hash(Key k) {
    return mix64(k.lo ^ mix64(k.hi + 0x517cc1b727220a95ULL));
}

// An open-addressed table is materially smaller than a node-heavy standard
// hash table for the millions of k-mers in a metagenome.  A zero count marks
// an unused slot, while real counts saturate at 65535.
class CountTable {
public:
    CountTable() { reserve(1u << 20); }

    CountTable(const CountTable&) = delete;
    CountTable& operator=(const CountTable&) = delete;
    CountTable(CountTable&&) noexcept = default;
    CountTable& operator=(CountTable&&) noexcept = default;

    void add(Key key) {
        if ((used_ + 1) * 10 >= capacity_ * 7) rehash(capacity_ * 2);
        size_t p = find_slot(key);
        if (counts_[p] == 0) {
            keys_lo_[p] = key.lo;
            keys_hi_[p] = key.hi;
            counts_[p] = 1;
            ++used_;
        } else if (counts_[p] != std::numeric_limits<uint16_t>::max()) {
            ++counts_[p];
        }
    }

    uint16_t get(Key key) const {
        size_t p = find_slot(key);
        return counts_[p];
    }

    size_t size() const { return used_; }
    size_t capacity() const { return capacity_; }

    template <typename F>
    void for_each(F&& f) const {
        for (size_t i = 0; i < capacity_; ++i) {
            if (counts_[i] != 0) {
                f(Key{keys_lo_[i], keys_hi_[i]}, counts_[i]);
            }
        }
    }

private:
    std::vector<uint64_t> keys_lo_;
    std::vector<uint64_t> keys_hi_;
    std::vector<uint16_t> counts_;
    size_t capacity_ = 0;
    size_t used_ = 0;

    void reserve(size_t cap) {
        capacity_ = 1;
        while (capacity_ < cap) capacity_ <<= 1;
        keys_lo_.assign(capacity_, 0);
        keys_hi_.assign(capacity_, 0);
        counts_.assign(capacity_, 0);
    }

    size_t find_slot(Key key) const {
        size_t p = static_cast<size_t>(key_hash(key)) & (capacity_ - 1);
        while (counts_[p] != 0 &&
               (keys_lo_[p] != key.lo || keys_hi_[p] != key.hi)) {
            p = (p + 1) & (capacity_ - 1);
        }
        return p;
    }

    void rehash(size_t new_capacity) {
        std::vector<uint64_t> old_lo;
        std::vector<uint64_t> old_hi;
        std::vector<uint16_t> old_counts;
        old_lo.swap(keys_lo_);
        old_hi.swap(keys_hi_);
        old_counts.swap(counts_);
        size_t old_capacity = capacity_;
        reserve(new_capacity);
        used_ = 0;
        for (size_t i = 0; i < old_capacity; ++i) {
            if (old_counts[i] == 0) continue;
            Key key{old_lo[i], old_hi[i]};
            size_t p = find_slot(key);
            keys_lo_[p] = key.lo;
            keys_hi_[p] = key.hi;
            counts_[p] = old_counts[i];
            ++used_;
        }
    }
};

// The second table maps a solid k-mer to its compact node number.
class IdTable {
public:
    IdTable() { reserve(1u << 20); }

    void reserve_for(size_t n) {
        size_t cap = 1;
        while (cap * 7 / 10 < n) cap <<= 1;
        if (cap > capacity_) rehash(cap);
    }

    void insert(Key key, uint32_t id) {
        if ((used_ + 1) * 10 >= capacity_ * 7) rehash(capacity_ * 2);
        size_t p = find_slot(key);
        if (ids_[p] == BAD_ID) {
            keys_lo_[p] = key.lo;
            keys_hi_[p] = key.hi;
            ids_[p] = id;
            ++used_;
        } else {
            ids_[p] = id;
        }
    }

    uint32_t find(Key key) const {
        size_t p = find_slot(key);
        return ids_[p];
    }

private:
    std::vector<uint64_t> keys_lo_;
    std::vector<uint64_t> keys_hi_;
    std::vector<uint32_t> ids_;
    size_t capacity_ = 0;
    size_t used_ = 0;

    void reserve(size_t cap) {
        capacity_ = 1;
        while (capacity_ < cap) capacity_ <<= 1;
        keys_lo_.assign(capacity_, 0);
        keys_hi_.assign(capacity_, 0);
        ids_.assign(capacity_, BAD_ID);
    }

    size_t find_slot(Key key) const {
        size_t p = static_cast<size_t>(key_hash(key)) & (capacity_ - 1);
        while (ids_[p] != BAD_ID &&
               (keys_lo_[p] != key.lo || keys_hi_[p] != key.hi)) {
            p = (p + 1) & (capacity_ - 1);
        }
        return p;
    }

    void rehash(size_t new_capacity) {
        std::vector<uint64_t> old_lo;
        std::vector<uint64_t> old_hi;
        std::vector<uint32_t> old_ids;
        old_lo.swap(keys_lo_);
        old_hi.swap(keys_hi_);
        old_ids.swap(ids_);
        size_t old_capacity = capacity_;
        reserve(new_capacity);
        used_ = 0;
        for (size_t i = 0; i < old_capacity; ++i) {
            if (old_ids[i] == BAD_ID) continue;
            Key key{old_lo[i], old_hi[i]};
            size_t p = find_slot(key);
            keys_lo_[p] = key.lo;
            keys_hi_[p] = key.hi;
            ids_[p] = old_ids[i];
            ++used_;
        }
    }
};

unsigned encode_base(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

char decode_base(unsigned b) {
    static constexpr char bases[] = {'A', 'C', 'G', 'T'};
    return bases[b & 3U];
}

std::string decode_key(Key key) {
    std::string out;
    out.resize(K);
    for (int i = 0; i < K; ++i) {
        int shift = 2 * (K - 1 - i);
        unsigned b;
        if (shift < 64) {
            b = static_cast<unsigned>((key.lo >> shift) & 3ULL);
        } else {
            b = static_cast<unsigned>((key.hi >> (shift - 64)) & 3ULL);
        }
        out[i] = decode_base(b);
    }
    return out;
}

Key right_candidate(Key f, Key r, unsigned b) {
    Key nf = shl2(f);
    nf.lo |= b;
    nf = mask_key(nf);
    Key nr = shr2(r);
    Key prefix = top_base(complement_base(b));
    nr.lo |= prefix.lo;
    nr.hi |= prefix.hi;
    return canonical(nf, nr);
}

Key left_candidate(Key f, Key r, unsigned b) {
    Key nf = shr2(f);
    Key prefix = top_base(b);
    nf.lo |= prefix.lo;
    nf.hi |= prefix.hi;
    Key nr = shl2(r);
    nr.lo |= complement_base(b);
    nr = mask_key(nr);
    return canonical(nf, nr);
}

std::vector<std::string> split_csv(const std::string& text) {
    std::vector<std::string> out;
    size_t begin = 0;
    while (begin <= text.size()) {
        size_t end = text.find(',', begin);
        if (end == std::string::npos) end = text.size();
        std::string item = text.substr(begin, end - begin);
        size_t first = item.find_first_not_of(" \t\r\n");
        size_t last = item.find_last_not_of(" \t\r\n");
        if (first != std::string::npos) out.push_back(item.substr(first, last - first + 1));
        if (end == text.size()) break;
        begin = end + 1;
    }
    return out;
}

struct InputSet {
    std::string sample;
    std::string tech;
    std::vector<fs::path> files;
};

std::vector<InputSet> read_manifest(const fs::path& manifest) {
    std::ifstream in(manifest);
    if (!in) throw std::runtime_error("cannot open manifest: " + manifest.string());
    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error("empty manifest");
    std::vector<InputSet> sets;
    fs::path base = fs::absolute(manifest).parent_path();
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::vector<std::string> fields;
        size_t begin = 0;
        while (begin <= line.size()) {
            size_t end = line.find('\t', begin);
            if (end == std::string::npos) end = line.size();
            fields.push_back(line.substr(begin, end - begin));
            if (end == line.size()) break;
            begin = end + 1;
        }
        if (fields.size() < 3) continue;
        InputSet set;
        set.sample = fields[0];
        set.tech = fields[1];
        for (const auto& f : split_csv(fields[2])) {
            fs::path p(f);
            if (!p.is_absolute()) p = base / p;
            set.files.push_back(p);
        }
        sets.push_back(std::move(set));
    }
    return sets;
}

template <typename F>
void for_each_sequence(const fs::path& path, F&& callback) {
    gzFile file = gzopen(path.c_str(), "rb");
    if (!file) throw std::runtime_error("cannot open reads: " + path.string());
    std::vector<char> buffer(1u << 20);
    std::string seq;
    while (gzgets(file, buffer.data(), static_cast<int>(buffer.size()))) {
        if (!gzgets(file, buffer.data(), static_cast<int>(buffer.size()))) break;
        seq.assign(buffer.data());
        while (!seq.empty() && (seq.back() == '\n' || seq.back() == '\r')) seq.pop_back();
        callback(std::string_view(seq));
        if (!gzgets(file, buffer.data(), static_cast<int>(buffer.size()))) break;
        if (!gzgets(file, buffer.data(), static_cast<int>(buffer.size()))) break;
    }
    gzclose(file);
}

template <typename F>
void for_each_kmer(const std::string_view& seq, F&& callback) {
    Key f;
    Key r;
    int run = 0;
    for (char c : seq) {
        unsigned b = encode_base(c);
        if (b > 3) {
            run = 0;
            f = Key{};
            r = Key{};
            continue;
        }
        f = shl2(f);
        f.lo |= b;
        f = mask_key(f);
        ++run;
        if (run < K) continue;
        if (run == K) {
            r = reverse_complement(f);
        } else {
            r = shr2(r);
            Key prefix = top_base(complement_base(b));
            r.lo |= prefix.lo;
            r.hi |= prefix.hi;
        }
        callback(canonical(f, r));
    }
}

struct Node {
    Key key;
    Key rc;
    uint16_t abundance = 0;
    uint8_t left = 0;
    uint8_t right = 0;
};

uint8_t complement_mask(uint8_t mask) {
    uint8_t out = 0;
    for (unsigned b = 0; b < 4; ++b) {
        if (mask & (1u << b)) out |= static_cast<uint8_t>(1u << (3u - b));
    }
    return out;
}

int popcount4(uint8_t x) {
    return ((x & 1) != 0) + ((x & 2) != 0) + ((x & 4) != 0) + ((x & 8) != 0);
}

struct Edge {
    uint32_t target = BAD_ID;
    uint8_t orient = 0;
};

class GraphAssembler {
public:
    explicit GraphAssembler(CountTable&& counts) : counts_(std::move(counts)) {}

    void build() {
        constexpr uint16_t minimum_count = 2;
        size_t solid = 0;
        counts_.for_each([&](Key, uint16_t n) {
            if (n >= minimum_count) ++solid;
        });
        if (solid == 0) return;

        nodes_.reserve(solid);
        ids_.reserve_for(solid);
        counts_.for_each([&](Key key, uint16_t n) {
            if (n < minimum_count) return;
            uint32_t id = static_cast<uint32_t>(nodes_.size());
            nodes_.push_back(Node{key, reverse_complement(key), n, 0, 0});
            ids_.insert(key, id);
        });

        for (Node& node : nodes_) {
            Key f = node.key;
            Key r = node.rc;
            uint8_t left = 0;
            uint8_t right = 0;
            for (unsigned b = 0; b < 4; ++b) {
                if (ids_.find(left_candidate(f, r, b)) != BAD_ID) {
                    left |= static_cast<uint8_t>(1u << b);
                }
                if (ids_.find(right_candidate(f, r, b)) != BAD_ID) {
                    right |= static_cast<uint8_t>(1u << b);
                }
            }
            node.left = left;
            node.right = right;
        }
        visited_.assign(nodes_.size() * 2, 0);
    }

    template <typename Emit>
    void emit_contigs(Emit&& emit) {
        if (nodes_.empty()) return;
        for (uint32_t id = 0; id < nodes_.size(); ++id) {
            for (uint8_t orient = 0; orient < 2; ++orient) {
                uint8_t out = outgoing(id, orient);
                if (out == 0) continue;
                if (popcount4(incoming(id, orient)) != 1 || popcount4(out) != 1) {
                    for (unsigned b = 0; b < 4; ++b) {
                        if ((out & (1u << b)) && !is_visited(id, orient, b)) {
                            std::string seq = walk(id, orient, b, false);
                            if (seq.size() >= 500) emit(std::move(seq));
                        }
                    }
                }
            }
        }

        // A component with no boundary is a simple cycle.  Emit one path for
        // each still-unvisited cycle; the visited reverse edge suppresses the
        // reverse-complement duplicate.
        for (uint32_t id = 0; id < nodes_.size(); ++id) {
            for (uint8_t orient = 0; orient < 2; ++orient) {
                uint8_t out = outgoing(id, orient);
                for (unsigned b = 0; b < 4; ++b) {
                    if ((out & (1u << b)) && !is_visited(id, orient, b)) {
                        std::string seq = walk(id, orient, b, true);
                        if (seq.size() >= 500) emit(std::move(seq));
                    }
                }
            }
        }
    }

    size_t node_count() const { return nodes_.size(); }

private:
    CountTable counts_;
    std::vector<Node> nodes_;
    IdTable ids_;
    std::vector<uint8_t> visited_;

    uint8_t& visited_slot(uint32_t id, uint8_t orient) {
        return visited_[static_cast<size_t>(id) * 2 + orient];
    }

    bool is_visited(uint32_t id, uint8_t orient, unsigned b) const {
        return (visited_[static_cast<size_t>(id) * 2 + orient] & (1u << b)) != 0;
    }

    uint8_t outgoing(uint32_t id, uint8_t orient) const {
        const Node& n = nodes_[id];
        return orient == 0 ? n.right : complement_mask(n.left);
    }

    uint8_t incoming(uint32_t id, uint8_t orient) const {
        const Node& n = nodes_[id];
        return orient == 0 ? n.left : complement_mask(n.right);
    }

    Edge follow(uint32_t id, uint8_t orient, unsigned b) const {
        const Node& n = nodes_[id];
        Key f = orient == 0 ? n.key : n.rc;
        Key r = orient == 0 ? n.rc : n.key;
        Key nf = shl2(f);
        nf.lo |= b;
        nf = mask_key(nf);
        Key nr = shr2(r);
        Key prefix = top_base(complement_base(b));
        nr.lo |= prefix.lo;
        nr.hi |= prefix.hi;
        Key target_key = canonical(nf, nr);
        uint32_t target = ids_.find(target_key);
        if (target == BAD_ID) return {};
        uint8_t target_orient = (target_key == nf) ? 0 : 1;
        return Edge{target, target_orient};
    }

    void mark_edge(uint32_t id, uint8_t orient, unsigned b, Edge edge) {
        visited_slot(id, orient) |= static_cast<uint8_t>(1u << b);
        // The reverse-complement traversal of the same physical edge goes
        // out of the opposite orientation at the target.
        visited_slot(edge.target, static_cast<uint8_t>(edge.orient ^ 1u)) |=
            static_cast<uint8_t>(1u << complement_base(b));
    }

    std::string walk(uint32_t start_id, uint8_t start_orient,
                     unsigned first_base, bool cycle) {
        std::string seq = decode_key(start_orient == 0 ? nodes_[start_id].key
                                                        : nodes_[start_id].rc);
        uint32_t id = start_id;
        uint8_t orient = start_orient;
        unsigned b = first_base;
        size_t steps = 0;
        const size_t max_steps = nodes_.size() * 2 + static_cast<size_t>(K) + 10;
        while (steps++ < max_steps) {
            if (is_visited(id, orient, b)) break;
            Edge edge = follow(id, orient, b);
            if (edge.target == BAD_ID) break;
            mark_edge(id, orient, b, edge);
            seq.push_back(decode_base(b));
            id = edge.target;
            orient = edge.orient;
            if (cycle && id == start_id && orient == start_orient) break;

            uint8_t out = outgoing(id, orient);
            if (popcount4(incoming(id, orient)) != 1 || popcount4(out) != 1) break;
            b = static_cast<unsigned>(__builtin_ctz(static_cast<unsigned>(out)));
        }
        return seq;
    }
};

void write_fasta_record(std::ofstream& out, size_t& number, const std::string& seq) {
    out << ">cautious_" << number++ << " len=" << seq.size() << '\n';
    for (size_t i = 0; i < seq.size(); i += 80) {
        out.write(seq.data() + i, static_cast<std::streamsize>(std::min<size_t>(80, seq.size() - i)));
        out.put('\n');
    }
}

int run(const fs::path& manifest, const fs::path& output, int threads) {
    (void)threads;
    auto sets = read_manifest(manifest);
    if (sets.empty()) throw std::runtime_error("manifest contains no samples");

    CountTable counts;
    uint64_t reads = 0;
    for (const auto& set : sets) {
        if (set.tech != "illumina") {
            throw std::runtime_error("cautious accepts illumina manifests only");
        }
        if (set.files.empty()) throw std::runtime_error("sample has no read files: " + set.sample);
        for (const auto& path : set.files) {
            std::cerr << "counting " << path << '\n';
            for_each_sequence(path, [&](std::string_view seq) {
                ++reads;
                for_each_kmer(seq, [&](Key key) { counts.add(key); });
            });
        }
    }
    std::cerr << "reads=" << reads << " distinct_kmers=" << counts.size() << '\n';

    GraphAssembler graph(std::move(counts));
    graph.build();
    std::cerr << "solid_nodes=" << graph.node_count() << '\n';

    fs::path parent = output.parent_path();
    if (!parent.empty()) fs::create_directories(parent);
    std::ofstream out(output);
    if (!out) throw std::runtime_error("cannot write output: " + output.string());
    size_t number = 0;
    graph.emit_contigs([&](std::string&& seq) {
        write_fasta_record(out, number, seq);
    });
    out.close();
    std::cerr << "contigs=" << number << '\n';
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: assembler <manifest.tsv> <out.fa> <threads>\n";
        return 2;
    }
    g_top_shift = 2 * (K - 1);
    int high_bits = 2 * K - 64;
    uint64_t low_bits = std::min(64, 2 * K);
    uint64_t low_mask = low_bits == 64 ? ~0ULL : ((1ULL << low_bits) - 1ULL);
    g_mask = Key{low_mask, high_bits <= 0 ? 0ULL
                                          : (high_bits >= 64 ? ~0ULL
                                                             : ((1ULL << high_bits) - 1ULL))};
    try {
        int threads = std::max(1, std::atoi(argv[3]));
        return run(fs::path(argv[1]), fs::path(argv[2]), threads);
    } catch (const std::exception& e) {
        std::cerr << "cautious: " << e.what() << '\n';
        return 1;
    }
}
