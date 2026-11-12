#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

namespace inflate_ns {

struct HuffTable {
    uint32_t fast[512];
    uint16_t count[16];
    uint16_t offsets[16];
    uint16_t symbols[320];
    int max_len = 0;

    bool build(const uint8_t* lengths, int num_syms) {
        std::memset(count, 0, sizeof(count));
        max_len = 0;
        for (int i = 0; i < num_syms; ++i) {
            if (lengths[i] > 15) return false;
            count[lengths[i]]++;
            if (lengths[i] > max_len) max_len = lengths[i];
        }
        if (count[0] == num_syms) {
            std::memset(fast, 0, sizeof(fast));
            return true;
        }
        offsets[1] = 0;
        for (int len = 1; len < 15; ++len) {
            offsets[len + 1] = offsets[len] + count[len];
        }
        uint16_t work[16];
        std::memcpy(work, offsets, sizeof(offsets));
        for (int i = 0; i < num_syms; ++i) {
            uint8_t l = lengths[i];
            if (l > 0) {
                symbols[work[l]++] = (uint16_t)i;
            }
        }
        std::memset(fast, 0, sizeof(fast));
        uint32_t code = 0;
        for (int len = 1; len <= 9; ++len) {
            code <<= 1;
            int n = count[len];
            int off = offsets[len];
            for (int i = 0; i < n; ++i) {
                uint16_t sym = symbols[off + i];
                uint32_t rev = 0;
                uint32_t c = code + i;
                for (int b = 0; b < len; ++b) {
                    rev = (rev << 1) | (c & 1);
                    c >>= 1;
                }
                uint32_t entry = ((uint32_t)len << 16) | sym;
                uint32_t step = 1u << len;
                for (uint32_t idx = rev; idx < 512; idx += step) {
                    fast[idx] = entry;
                }
            }
            code += n;
        }
        return true;
    }
};

struct BitReader {
    const uint8_t* ptr;
    const uint8_t* end;
    uint64_t bitbuf = 0;
    int bitcnt = 0;

    BitReader(const uint8_t* p, size_t len) : ptr(p), end(p + len) {}

    inline void refill() {
        while (bitcnt <= 56 && ptr < end) {
            bitbuf |= (uint64_t)(*ptr++) << bitcnt;
            bitcnt += 8;
        }
    }

    inline uint32_t bits(int n) {
        if (bitcnt < n) refill();
        uint32_t val = (uint32_t)(bitbuf & ((1ULL << n) - 1));
        bitbuf >>= n;
        bitcnt -= n;
        return val;
    }

    inline void align_byte() {
        int skip = bitcnt & 7;
        bitbuf >>= skip;
        bitcnt -= skip;
    }

    inline uint32_t decode(const HuffTable& ht) {
        if (bitcnt < 15) refill();
        uint32_t entry = ht.fast[bitbuf & 511];
        if (entry != 0) {
            int len = entry >> 16;
            bitbuf >>= len;
            bitcnt -= len;
            return entry & 0xFFFF;
        }
        uint64_t b = bitbuf;
        int code = 0;
        int first = 0;
        for (int len = 1; len <= 15; ++len) {
            code |= (int)(b & 1);
            b >>= 1;
            int cnt = ht.count[len];
            if (code - first < cnt) {
                bitbuf >>= len;
                bitcnt -= len;
                return ht.symbols[ht.offsets[len] + (code - first)];
            }
            first = (first + cnt) << 1;
            code <<= 1;
        }
        return 0xFFFF;
    }
};

static const uint16_t LEN_BASE[29] = {
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
    35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258
};
static const uint8_t LEN_EXTRA[29] = {
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
    3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0
};
static const uint16_t DIST_BASE[30] = {
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193,
    257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145,
    8193, 12289, 16385, 24577
};
static const uint8_t DIST_EXTRA[30] = {
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,
    7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13
};
static const uint8_t CL_ORDER[19] = {
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
};

bool inflate_raw(const uint8_t* src, size_t src_len, uint8_t* dst, size_t dst_cap, size_t* out_len) {
    BitReader br(src, src_len);
    uint8_t* out = dst;
    uint8_t* out_end = dst + dst_cap;

    HuffTable lit_ht, dist_ht, cl_ht;
    uint8_t lengths[320];

    bool bfinal = false;
    while (!bfinal) {
        bfinal = br.bits(1) != 0;
        uint32_t btype = br.bits(2);
        if (btype == 0) {
            br.align_byte();
            uint32_t len = br.bits(16);
            uint32_t nlen = br.bits(16);
            (void)nlen;
            if (out + len > out_end) return false;
            while (len > 0 && br.bitcnt >= 8) {
                *out++ = (uint8_t)(br.bitbuf & 0xFF);
                br.bitbuf >>= 8;
                br.bitcnt -= 8;
                len--;
            }
            if (len > 0) {
                if (br.ptr + len > br.end) return false;
                std::memcpy(out, br.ptr, len);
                br.ptr += len;
                out += len;
            }
        } else if (btype == 1 || btype == 2) {
            if (btype == 1) {
                for (int i = 0; i <= 143; ++i) lengths[i] = 8;
                for (int i = 144; i <= 255; ++i) lengths[i] = 9;
                for (int i = 256; i <= 279; ++i) lengths[i] = 7;
                for (int i = 280; i <= 287; ++i) lengths[i] = 8;
                lit_ht.build(lengths, 288);
                for (int i = 0; i < 32; ++i) lengths[i] = 5;
                dist_ht.build(lengths, 32);
            } else {
                int hlit = br.bits(5) + 257;
                int hdist = br.bits(5) + 1;
                int hclen = br.bits(4) + 4;
                uint8_t cl_lengths[19] = {0};
                for (int i = 0; i < hclen; ++i) {
                    cl_lengths[CL_ORDER[i]] = (uint8_t)br.bits(3);
                }
                if (!cl_ht.build(cl_lengths, 19)) return false;
                int total = hlit + hdist;
                int idx = 0;
                while (idx < total) {
                    uint32_t sym = cl_ht.max_len > 0 ? br.decode(cl_ht) : 0;
                    if (sym < 16) {
                        lengths[idx++] = (uint8_t)sym;
                    } else if (sym == 16) {
                        if (idx == 0) return false;
                        int rep = br.bits(2) + 3;
                        uint8_t prev = lengths[idx - 1];
                        while (rep-- > 0 && idx < total) lengths[idx++] = prev;
                    } else if (sym == 17) {
                        int rep = br.bits(3) + 3;
                        while (rep-- > 0 && idx < total) lengths[idx++] = 0;
                    } else if (sym == 18) {
                        int rep = br.bits(7) + 11;
                        while (rep-- > 0 && idx < total) lengths[idx++] = 0;
                    } else {
                        return false;
                    }
                }
                if (!lit_ht.build(lengths, hlit)) return false;
                if (!dist_ht.build(lengths + hlit, hdist)) return false;
            }

            while (true) {
                uint32_t sym = br.decode(lit_ht);
                if (sym < 256) {
                    if (out >= out_end) return false;
                    *out++ = (uint8_t)sym;
                } else if (sym == 256) {
                    break;
                } else if (sym <= 285) {
                    int lidx = sym - 257;
                    uint32_t len = LEN_BASE[lidx] + (LEN_EXTRA[lidx] ? br.bits(LEN_EXTRA[lidx]) : 0);
                    uint32_t dsym = br.decode(dist_ht);
                    if (dsym >= 30) return false;
                    uint32_t dist = DIST_BASE[dsym] + (DIST_EXTRA[dsym] ? br.bits(DIST_EXTRA[dsym]) : 0);
                    if (dist > (size_t)(out - dst) || out + len > out_end) return false;
                    uint8_t* copy_src = out - dist;
                    if (dist >= len) {
                        std::memcpy(out, copy_src, len);
                        out += len;
                    } else {
                        for (uint32_t i = 0; i < len; ++i) {
                            *out++ = *copy_src++;
                        }
                    }
                } else {
                    return false;
                }
            }
        } else {
            return false;
        }
    }
    *out_len = (size_t)(out - dst);
    return true;
}

} // namespace inflate_ns

struct BgzfBlock {
    size_t cdata_offset;
    uint32_t cdata_len;
    uint32_t ulen;
    size_t uoffset;
};

std::string load_chr20_fasta(const std::string& path) {
    int fd = open(path.c_str(), O_RDONLY);
    if (fd < 0) {
        std::perror("open fasta");
        std::exit(1);
    }
    struct stat st;
    fstat(fd, &st);
    size_t fsize = st.st_size;
    const char* map = (const char*)mmap(nullptr, fsize, PROT_READ, MAP_PRIVATE, fd, 0);
    std::string seq;
    seq.reserve(65000000);

    size_t i = 0;
    bool in_chr20 = false;
    while (i < fsize) {
        if (map[i] == '>') {
            if (in_chr20) break;
            size_t line_end = i + 1;
            while (line_end < fsize && map[line_end] != '\n') line_end++;
            std::string header(map + i + 1, line_end - (i + 1));
            std::istringstream iss(header);
            std::string name;
            iss >> name;
            if (name == "chr20") in_chr20 = true;
            i = line_end + 1;
        } else {
            size_t line_end = i;
            while (line_end < fsize && map[line_end] != '\n') line_end++;
            if (in_chr20) {
                size_t len = line_end - i;
                while (len > 0 && (map[i + len - 1] == '\r' || map[i + len - 1] == ' ')) len--;
                size_t old_sz = seq.size();
                seq.resize(old_sz + len);
                char* dst = &seq[old_sz];
                const char* src = map + i;
                for (size_t k = 0; k < len; ++k) {
                    char c = src[k];
                    dst[k] = (c >= 'a' && c <= 'z') ? (c - 32) : c;
                }
            }
            i = line_end + 1;
        }
    }
    munmap((void*)map, fsize);
    close(fd);
    return seq;
}

enum Platform { PL_ILLUMINA = 0, PL_PACBIO = 1, PL_ONT = 2 };

static inline int base_to_idx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static const int8_t BAM_TO_IDX[16] = {
    -1, 0, 1, -1, 2, -1, -1, -1, 3, -1, -1, -1, -1, -1, -1, -1
};
static const char BAM_TO_CHAR[16] = {
    '=', 'A', 'C', 'M', 'G', 'R', 'S', 'V', 'T', 'W', 'Y', 'H', 'K', 'D', 'B', 'N'
};
static const char IDX_TO_BASE[4] = {'A', 'C', 'G', 'T'};

struct PileupSite {
    uint16_t depth = 0;
    uint16_t base_cnt[4] = {0, 0, 0, 0};
    uint16_t hq_cnt[4] = {0, 0, 0, 0};
    uint8_t tip_cnt[4] = {0, 0, 0, 0};
    uint32_t qual_sum[4] = {0, 0, 0, 0};
    uint32_t zyg_qual_sum[4] = {0, 0, 0, 0};
    uint32_t mapq_sum[4] = {0, 0, 0, 0};
};

struct IndelStat {
    uint16_t count = 0;
    uint16_t fwd = 0;
    uint16_t rev = 0;
};

struct BamReadView {
    int32_t pos0;
    int32_t end0;
    uint8_t mapq;
    uint16_t flag;
    int32_t l_seq;
    uint32_t n_cigar;
    const uint32_t* cigars;
    const uint8_t* seq_ptr;
    const uint8_t* qual_ptr;
    uint32_t left_clip;
    uint32_t right_clip;
};

struct OwnedBamRead {
    int32_t pos0;
    int32_t end0;
    uint8_t mapq;
    uint16_t flag;
    int32_t l_seq;
    uint32_t left_clip;
    uint32_t right_clip;
    std::vector<uint32_t> cigars;
    std::vector<uint8_t> seq;
    std::vector<uint8_t> qual;
};

static inline char get_bam_base(const uint8_t* seq_ptr, int32_t qp) {
    uint8_t b4 = (seq_ptr[qp >> 1] >> ((~qp & 1) << 2)) & 0xF;
    return BAM_TO_CHAR[b4];
}

// Extract CG:B,I long-read cigar if present when n_cigar_op == 2 and op0 == S and op1 == N
static inline void resolve_cigar(
    const uint8_t* rec, uint32_t block_size, uint8_t l_read_name,
    uint16_t n_cigar_op, int32_t l_seq,
    const uint32_t*& cigars_out, uint32_t& n_cigar_out,
    const uint8_t*& seq_out, const uint8_t*& qual_out)
{
    const uint32_t* c_ptr = (const uint32_t*)(rec + 32 + l_read_name);
    seq_out = (const uint8_t*)(c_ptr + n_cigar_op);
    qual_out = seq_out + ((l_seq + 1) >> 1);
    cigars_out = c_ptr;
    n_cigar_out = n_cigar_op;

    if (n_cigar_op == 2 && (c_ptr[0] & 0xF) == 4 && (c_ptr[1] & 0xF) == 3) {
        const uint8_t* aux = qual_out + l_seq;
        const uint8_t* end = rec + block_size;
        while (aux + 4 <= end) {
            uint8_t t0 = aux[0], t1 = aux[1], val_type = aux[2];
            aux += 3;
            if (t0 == 'C' && t1 == 'G' && val_type == 'B' && aux + 5 <= end && aux[0] == 'I') {
                uint32_t cnt = *(const uint32_t*)(aux + 1);
                if (aux + 5 + 4ULL * cnt <= end) {
                    cigars_out = (const uint32_t*)(aux + 5);
                    n_cigar_out = cnt;
                }
                return;
            }
            // Advance past auxiliary tag
            switch (val_type) {
                case 'A': case 'c': case 'C': aux += 1; break;
                case 's': case 'S': aux += 2; break;
                case 'i': case 'I': case 'f': aux += 4; break;
                case 'd': aux += 8; break;
                case 'Z': case 'H':
                    while (aux < end && *aux != 0) aux++;
                    if (aux < end) aux++;
                    break;
                case 'B': {
                    if (aux + 5 > end) { aux = end; break; }
                    uint8_t sub = aux[0];
                    uint32_t cnt = *(const uint32_t*)(aux + 1);
                    aux += 5;
                    size_t esz = (sub == 'c' || sub == 'C') ? 1 : ((sub == 's' || sub == 'S') ? 2 : 4);
                    aux += cnt * esz;
                    break;
                }
                default: aux = end; break;
            }
        }
    }
}

// Compute repeat extent starting near p
static uint32_t compute_active_end(const std::string& ref, uint32_t p, uint32_t max_del) {
    uint32_t best_end = std::min((uint32_t)ref.size(), p + 2 + max_del);
    for (uint32_t off = 0; off <= 4; ++off) {
        uint32_t s = p + off;
        if (s + 4 >= ref.size()) break;
        for (uint32_t period = 1; period <= 16; ++period) {
            if (s + 2 * period >= ref.size()) break;
            uint32_t e = s + period;
            while (e < ref.size() && ref[e] == ref[s + ((e - s) % period)]) {
                e++;
            }
            if (e - s >= std::max(4u, 2u * period)) {
                if (e > best_end) best_end = e;
            }
        }
    }
    return std::min((uint32_t)ref.size(), best_end);
}

//Compute homopolymer length at p
static uint32_t compute_hp_len(const std::string& ref, uint32_t p) {
    if (p + 1 >= ref.size()) return 1;
    char c = ref[p + 1];
    uint32_t e = p + 1;
    while (e < ref.size() && ref[e] == c) e++;
    uint32_t s = p + 1;
    while (s > 0 && ref[s - 1] == c) s--;
    return e - s;
}

// Score read segment S (with qualities Q) against haplotype segment H when both endpoints are anchored
static double score_anchored_segment(
    const char* r_seq, const uint8_t* r_qual, int r_len,
    const char* h_seq, int h_len,
    Platform pl, uint32_t hp_len, bool both_anchored)
{
    if (r_len == h_len) {
        double ll = 0.0;
        double mm_scale = both_anchored ? 0.04 : 0.10;
        for (int i = 0; i < r_len; ++i) {
            if (r_seq[i] != h_seq[i] && r_seq[i] != 'N') {
                int q = std::min<int>(25, r_qual ? r_qual[i] : 20);
                if (q < 8) q = 8;
                ll -= mm_scale * q;
            }
        }
        return ll;
    }
    int diff = std::abs(r_len - h_len);
    int min_len = std::min(r_len, h_len);
    const char* short_s = (r_len < h_len) ? r_seq : h_seq;
    const char* long_s  = (r_len < h_len) ? h_seq : r_seq;

    int cur_mm = 0;
    for (int i = 0; i < min_len; ++i) {
        if (short_s[i] != long_s[i + diff]) cur_mm++;
    }
    int best_mm = cur_mm;
    for (int split = 0; split < min_len; ++split) {
        if (short_s[split] != long_s[split + diff]) cur_mm--;
        if (short_s[split] != long_s[split]) cur_mm++;
        if (cur_mm < best_mm) best_mm = cur_mm;
    }

    double gap_pen = 2.5 + 0.45 * diff;
    if (pl == PL_ONT) {
        if (hp_len >= 5 && diff <= 2) gap_pen = 1.65 + 0.30 * diff;
        else gap_pen = 2.0 + 0.35 * diff;
    } else if (pl == PL_PACBIO) {
        if (hp_len >= 8 && diff == 1) gap_pen = 1.6;
        else gap_pen = 2.4 + 0.40 * diff;
    } else {
        if (hp_len >= 10 && diff == 1) gap_pen = 2.25;
    }
    return -gap_pen - 0.8 * best_mm;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: " << argv[0] << " <reads.bam> <ref.fa> <out.vcf> <threads>\n";
        return 1;
    }
    std::string bam_path = argv[1];
    std::string ref_path = argv[2];
    std::string out_path = argv[3];
    int num_threads = std::max(1, std::atoi(argv[4]));

    std::string ref = load_chr20_fasta(ref_path);
    if (ref.empty()) return 1;

    int fd = open(bam_path.c_str(), O_RDONLY);
    if (fd < 0) {
        std::perror("open bam");
        return 1;
    }
    struct stat st;
    fstat(fd, &st);
    size_t bam_size = st.st_size;
    const uint8_t* bam_map = (const uint8_t*)mmap(nullptr, bam_size, PROT_READ, MAP_PRIVATE, fd, 0);

    std::vector<BgzfBlock> blocks;
    blocks.reserve(bam_size / 16000 + 16);
    size_t pos = 0;
    while (pos + 28 <= bam_size) {
        if (bam_map[pos] != 31 || bam_map[pos + 1] != 139 || bam_map[pos + 2] != 8 || (bam_map[pos + 3] & 4) == 0) break;
        uint16_t xlen = *(const uint16_t*)(bam_map + pos + 10);
        uint16_t bsize = 0;
        size_t sub = pos + 12;
        size_t sub_end = sub + xlen;
        while (sub + 4 <= sub_end && sub_end <= bam_size) {
            uint8_t si1 = bam_map[sub], si2 = bam_map[sub + 1];
            uint16_t slen = *(const uint16_t*)(bam_map + sub + 2);
            if (si1 == 66 && si2 == 67 && slen == 2) bsize = *(const uint16_t*)(bam_map + sub + 4);
            sub += 4 + slen;
        }
        size_t block_total = (size_t)bsize + 1;
        if (bsize == 0 || pos + block_total > bam_size) break;
        size_t cdata_off = pos + 12 + xlen;
        uint32_t cdata_len = (uint32_t)(block_total - 12 - xlen - 8);
        uint32_t isize = *(const uint32_t*)(bam_map + pos + block_total - 4);
        if (isize > 0) blocks.push_back({cdata_off, cdata_len, isize, 0});
        pos += block_total;
    }

    std::vector<uint8_t> header_buf;
    size_t blocks_idx = 0;
    uint32_t l_text = 0;
    int32_t chr20_tid = -1;
    Platform platform = PL_ILLUMINA;
    std::string sample_name = "S1";
    size_t first_record_uoffset = 0;

    while (blocks_idx < blocks.size()) {
        size_t old_sz = header_buf.size();
        header_buf.resize(old_sz + blocks[blocks_idx].ulen);
        size_t out_len = 0;
        if (!inflate_ns::inflate_raw(
                bam_map + blocks[blocks_idx].cdata_offset,
                blocks[blocks_idx].cdata_len,
                header_buf.data() + old_sz,
                blocks[blocks_idx].ulen,
                &out_len)) {
            return 1;
        }
        blocks_idx++;
        if (header_buf.size() >= 8) {
            l_text = *(const uint32_t*)(header_buf.data() + 4);
            if (header_buf.size() >= 12 + l_text) {
                uint32_t n_ref = *(const uint32_t*)(header_buf.data() + 8 + l_text);
                size_t p = 12 + l_text;
                bool ok = true;
                for (uint32_t r = 0; r < n_ref; ++r) {
                    if (p + 4 > header_buf.size()) { ok = false; break; }
                    uint32_t l_name = *(const uint32_t*)(header_buf.data() + p);
                    if (p + 8 + l_name > header_buf.size()) { ok = false; break; }
                    std::string rname((const char*)(header_buf.data() + p + 4), l_name - 1);
                    if (rname == "chr20") chr20_tid = (int32_t)r;
                    p += 8 + l_name;
                }
                if (ok) {
                    first_record_uoffset = p;
                    break;
                }
            }
        }
    }

    std::string header_text((const char*)(header_buf.data() + 8), l_text);
    std::istringstream hiss(header_text);
    std::string hline;
    bool found_pl = false;
    while (std::getline(hiss, hline)) {
        if (hline.rfind("@RG\t", 0) == 0) {
            std::istringstream liss(hline);
            std::string tok;
            while (std::getline(liss, tok, '\t')) {
                if (!found_pl && tok.rfind("PL:", 0) == 0) {
                    std::string pl = tok.substr(3);
                    if (pl.find("PACBIO") != std::string::npos) platform = PL_PACBIO;
                    else if (pl.find("ONT") != std::string::npos) platform = PL_ONT;
                    else platform = PL_ILLUMINA;
                    found_pl = true;
                } else if (tok.rfind("SM:", 0) == 0) {
                    sample_name = tok.substr(3);
                    while (!sample_name.empty() && (sample_name.back() == '\r' || sample_name.back() == '\n'))
                        sample_name.pop_back();
                }
            }
        }
    }

    FILE* out = std::fopen(out_path.c_str(), "w");
    if (!out) return 1;
    std::fprintf(out, "##fileformat=VCFv4.2\n");
    std::fprintf(out, "##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    std::fprintf(out, "##contig=<ID=chr20,length=%zu>\n", ref.size());
    std::fprintf(out, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    std::fprintf(out, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n", sample_name.c_str());

    std::vector<PileupSite> sites(ref.size());
    std::map<uint32_t, std::map<std::string, IndelStat>> indel_counts;

    const size_t BATCH_BLOCKS = 4096;
    std::vector<uint8_t> chunk_buf;
    std::vector<uint8_t> carry_buf(header_buf.begin() + first_record_uoffset, header_buf.end());

    int32_t min_seen_pos = 0x7fffffff;
    int32_t max_seen_pos = -1;
    int32_t flushed_up_to = 0;
    uint32_t last_called_active_end = 0;
    uint16_t last_called_count = 0;

    struct CalledVar {
        uint32_t pos0;
        std::string ref_allele;
        std::string alt_allele;
        double qual;
        std::string gt;
    };
    std::vector<CalledVar> all_calls;
    std::vector<uint8_t> deleted_mask(ref.size(), 0); // 1 if inside a called deletion
    std::vector<uint8_t> near_indel_mask(ref.size(), 0); // 1 if within 3bp of a called indel
    std::vector<OwnedBamRead> carried_reads;

    size_t b_cur = blocks_idx;
    while (b_cur < blocks.size() || !carry_buf.empty()) {
        size_t b_end = std::min(blocks.size(), b_cur + BATCH_BLOCKS);
        size_t total_u = carry_buf.size();
        for (size_t bi = b_cur; bi < b_end; ++bi) {
            blocks[bi].uoffset = total_u;
            total_u += blocks[bi].ulen;
        }
        chunk_buf.resize(total_u);
        if (!carry_buf.empty()) {
            std::memcpy(chunk_buf.data(), carry_buf.data(), carry_buf.size());
            carry_buf.clear();
        }

        size_t n_batch = b_end - b_cur;
        if (n_batch > 0) {
            std::atomic<size_t> next_idx{0};
            auto worker = [&]() {
                while (true) {
                    size_t i = next_idx.fetch_add(1, std::memory_order_relaxed);
                    if (i >= n_batch) break;
                    const auto& blk = blocks[b_cur + i];
                    size_t out_len = 0;
                    inflate_ns::inflate_raw(
                        bam_map + blk.cdata_offset,
                        blk.cdata_len,
                        chunk_buf.data() + blk.uoffset,
                        blk.ulen,
                        &out_len);
                }
            };
            int t_use = (int)std::min((size_t)num_threads, n_batch);
            std::vector<std::thread> pool;
            for (int t = 1; t < t_use; ++t) pool.emplace_back(worker);
            worker();
            for (auto& th : pool) th.join();
        }
        b_cur = b_end;

        std::vector<BamReadView> batch_reads;
        batch_reads.reserve(carried_reads.size() + 300000);
        for (const auto& cr : carried_reads) {
            batch_reads.push_back({
                cr.pos0, cr.end0, cr.mapq, cr.flag, cr.l_seq,
                (uint32_t)cr.cigars.size(), cr.cigars.data(),
                cr.seq.data(), cr.qual.data(), cr.left_clip, cr.right_clip
            });
        }

        size_t rpos = 0;
        int32_t batch_max_pos0 = -1;
        while (rpos + 4 <= chunk_buf.size()) {
            uint32_t block_size = *(const uint32_t*)(chunk_buf.data() + rpos);
            if (rpos + 4 + block_size > chunk_buf.size()) break;
            const uint8_t* rec = chunk_buf.data() + rpos + 4;
            rpos += 4 + block_size;

            int32_t refID = *(const int32_t*)(rec + 0);
            int32_t pos0 = *(const int32_t*)(rec + 4);
            uint8_t l_read_name = rec[8];
            uint8_t mapq = rec[9];
            uint16_t n_cigar_op = *(const uint16_t*)(rec + 12);
            uint16_t flag = *(const uint16_t*)(rec + 14);
            int32_t l_seq = *(const int32_t*)(rec + 16);
            int32_t next_refID = *(const int32_t*)(rec + 20);
            int32_t next_pos0 = *(const int32_t*)(rec + 24);

            if (refID != chr20_tid || pos0 < 0 || l_seq <= 0) continue;
            if (flag & (0x4 | 0x100 | 0x200 | 0x400)) continue;
            if ((flag & 0x800) && (platform == PL_ILLUMINA || mapq < 20)) continue;
            if (mapq < 1) continue;

            const uint32_t* cigars = nullptr;
            uint32_t n_cigar = 0;
            const uint8_t* seq_ptr = nullptr;
            const uint8_t* qual_ptr = nullptr;
            resolve_cigar(rec, block_size, l_read_name, n_cigar_op, l_seq, cigars, n_cigar, seq_ptr, qual_ptr);
            if (n_cigar == 0) continue;

            uint32_t left_clip = 0, right_clip = 0;
            for (uint32_t ci = 0; ci < n_cigar; ++ci) {
                uint32_t op = cigars[ci] & 0xF;
                if (op == 4) left_clip += (cigars[ci] >> 4);
                else if (op == 5) continue;
                else break;
            }
            for (int32_t ci = (int32_t)n_cigar - 1; ci >= 0; --ci) {
                uint32_t op = cigars[ci] & 0xF;
                if (op == 4) right_clip += (cigars[ci] >> 4);
                else if (op == 5) continue;
                else break;
            }

            // Compute aligned end and mismatch counts
            int32_t r_end = pos0;
            int32_t q_cur = 0;
            int mm_cnt = 0;
            int mm_all = 0;
            for (uint32_t ci = 0; ci < n_cigar; ++ci) {
                uint32_t op = cigars[ci] & 0xF;
                uint32_t len = cigars[ci] >> 4;
                if (op == 0 || op == 7 || op == 8) {
                    if (platform == PL_ILLUMINA) {
                        for (uint32_t k = 0; k < len; ++k) {
                            uint32_t rp = (uint32_t)(r_end + k);
                            uint32_t qp = (uint32_t)(q_cur + k);
                            if (rp < ref.size()) {
                                uint8_t b4 = (seq_ptr[qp >> 1] >> ((~qp & 1) << 2)) & 0xF;
                                if (BAM_TO_CHAR[b4] != ref[rp]) {
                                    mm_all++;
                                    if (qual_ptr[qp] >= 20) mm_cnt++;
                                }
                            }
                        }
                    }
                    r_end += len;
                    q_cur += len;
                } else if (op == 1 || op == 4) {
                    q_cur += len;
                } else if (op == 2 || op == 3) {
                    r_end += len;
                }
            }

            if (pos0 < min_seen_pos) min_seen_pos = pos0;
            if (r_end > max_seen_pos) max_seen_pos = r_end;
            batch_max_pos0 = std::max(batch_max_pos0, pos0);

            batch_reads.push_back({pos0, r_end, mapq, flag, l_seq, n_cigar, cigars, seq_ptr, qual_ptr, left_clip, right_clip});

            // Skip discordant low-MAPQ pairs or heavily clipped/mismatched short reads
            bool skip_snv = false;
            bool skip_indel = false;
            int32_t overlap_end = -1;
            if (platform == PL_ILLUMINA) {
                if ((flag & 0x1) && !(flag & 0x2) && mapq < 30) skip_snv = true;
                if (left_clip + right_clip >= 28) skip_snv = true;
                if (mm_cnt >= 6 || mm_all >= 9) skip_snv = true;

                if ((flag & 0x1) && !(flag & 0x2) && mapq < 20) skip_indel = true;
                if (mm_cnt >= 7 || mm_all >= 12) skip_indel = true;

                // Deduplicate overlapping mates of the same DNA fragment
                if ((flag & 0x2) && next_refID == refID) {
                    if ((pos0 > next_pos0 && pos0 - next_pos0 < l_seq) || (pos0 == next_pos0 && (flag & 0x80))) {
                        overlap_end = next_pos0 + l_seq - 4;
                    }
                }
            }

            int32_t r_idx = pos0;
            int32_t q_idx = 0;
            uint32_t end_trim = (platform == PL_ILLUMINA) ? 1 : 12;
            bool is_rev = (flag & 0x10) != 0;

            for (uint32_t ci = 0; ci < n_cigar; ++ci) {
                uint32_t c = cigars[ci];
                uint32_t op = c & 0xF;
                uint32_t len = c >> 4;
                if (op == 0 || op == 7 || op == 8) {
                    if (!skip_snv) {
                        for (uint32_t k = 0; k < len; ++k) {
                            uint32_t rp = (uint32_t)(r_idx + k);
                            uint32_t qp = (uint32_t)(q_idx + k);
                            if ((int32_t)rp < overlap_end) continue;
                            if (rp < ref.size() && qp >= end_trim && qp + end_trim < (uint32_t)l_seq) {
                                if (left_clip >= 6 && qp < left_clip + 8) continue;
                                if (right_clip >= 6 && qp + right_clip + 8 >= (uint32_t)l_seq) continue;

                                uint8_t b4 = (seq_ptr[qp >> 1] >> ((~qp & 1) << 2)) & 0xF;
                                int8_t bidx = BAM_TO_IDX[b4];
                                uint8_t qv = qual_ptr[qp];
                                if (qv == 255) qv = (platform == PL_PACBIO) ? 30 : 22;
                                if (bidx >= 0 && qv >= 10) {
                                    bool at_tip = (platform == PL_ILLUMINA) && (qp < 4 || qp + 4 >= (uint32_t)l_seq);
                                    bool is_mm = (BAM_TO_CHAR[b4] != ref[rp]);
                                    if (at_tip && is_mm) {
                                        if (qv < 25 || left_clip > 0 || right_clip > 0 || mm_all >= 3) continue;
                                    }
                                    uint8_t eff_q = qv;
                                    uint8_t zyg_q = qv;
                                    if (platform == PL_ILLUMINA && qv <= 14) {
                                        eff_q = 6;
                                        zyg_q = 6;
                                    } else {
                                        eff_q = std::min<uint8_t>(26, std::min(qv, mapq));
                                        if (mapq >= 55) {
                                            zyg_q = std::min<uint8_t>(24, qv);
                                        } else if (mapq >= 40) {
                                            zyg_q = std::min<uint8_t>(18, qv);
                                        } else {
                                            zyg_q = std::min<uint8_t>(12, std::min(qv, mapq));
                                        }
                                    }
                                    auto& s = sites[rp];
                                    s.depth++;
                                    s.base_cnt[bidx]++;
                                    if (qv >= 18) s.hq_cnt[bidx]++;
                                    if (at_tip && is_mm && s.tip_cnt[bidx] < 255) s.tip_cnt[bidx]++;
                                    s.qual_sum[bidx] += eff_q;
                                    s.zyg_qual_sum[bidx] += zyg_q;
                                    s.mapq_sum[bidx] += mapq;
                                }
                            }
                        }
                    }
                    r_idx += len;
                    q_idx += len;
                } else if (op == 1) { // Insertion
                    if (!skip_indel && r_idx > 0 && (uint32_t)r_idx < ref.size() && len <= 64 && q_idx >= 3 && q_idx + (int32_t)len + 3 <= l_seq) {
                        if (platform == PL_ILLUMINA && len == 1 && qual_ptr[q_idx] < 15) {
                            // Skip low-quality (Q<15) 1bp insertion base miscalls
                        } else {
                            std::string ins;
                            ins.resize(len);
                            for (uint32_t k = 0; k < len; ++k) {
                                ins[k] = get_bam_base(seq_ptr, q_idx + k);
                            }
                            int32_t anchor = r_idx - 1;
                            while (anchor > 0 && ref[anchor] == ins.back()) {
                                char last = ins.back();
                                for (size_t m = ins.size() - 1; m > 0; --m) ins[m] = ins[m - 1];
                                ins[0] = last;
                                anchor--;
                            }
                            std::string key = "I:" + ins;
                            auto& st_ind = indel_counts[(uint32_t)anchor][key];
                            st_ind.count++;
                            if (is_rev) st_ind.rev++; else st_ind.fwd++;
                        }
                    }
                    q_idx += len;
                } else if (op == 2) { // Deletion
                    if (!skip_indel && r_idx > 0 && (uint32_t)(r_idx + len) < ref.size() && len <= 64 && q_idx >= 3 && q_idx + 3 <= l_seq) {
                        int32_t anchor = r_idx - 1;
                        int32_t del_len = (int32_t)len;
                        while (anchor > 0 && ref[anchor] == ref[anchor + del_len]) {
                            anchor--;
                        }
                        std::string key = "D:" + std::to_string(del_len);
                        auto& st_ind = indel_counts[(uint32_t)anchor][key];
                        st_ind.count++;
                        if (is_rev) st_ind.rev++; else st_ind.fwd++;
                    }
                    r_idx += len;
                } else if (op == 4) {
                    q_idx += len;
                } else if (op == 3) {
                    r_idx += len;
                }
            }
        }

        // Determine safe coordinate up to which we can genotype indels in this batch
        bool is_last_batch = (b_cur >= blocks.size());
        int32_t batch_window = (platform == PL_ILLUMINA) ? 2000 : 60000;
        int32_t safe_indel_end = is_last_batch ? (max_seen_pos + 1) : std::max(flushed_up_to, batch_max_pos0 - batch_window);

        // Process candidate indel active regions in [flushed_up_to, safe_indel_end)
        auto it = indel_counts.lower_bound((uint32_t)flushed_up_to);
        while (it != indel_counts.end() && (int32_t)it->first < safe_indel_end) {
            uint32_t p = it->first;
            if (deleted_mask[p]) {
                it = indel_counts.erase(it);
                continue;
            }
            struct CandAllele {
                std::string key;
                bool is_ins;
                std::string ins_seq;
                uint32_t del_len;
                uint16_t count;
                uint16_t fwd;
                uint16_t rev;
            };
            std::vector<CandAllele> cands;
            uint32_t total_indel_reads = 0;
            for (const auto& kv : it->second) {
                total_indel_reads += kv.second.count;
                bool is_ins = (kv.first[0] == 'I');
                std::string sub = kv.first.substr(2);
                uint32_t dlen = is_ins ? 0 : (uint32_t)std::stoul(sub);
                cands.push_back({kv.first, is_ins, is_ins ? sub : "", dlen, kv.second.count, kv.second.fwd, kv.second.rev});
            }
            std::sort(cands.begin(), cands.end(), [](const CandAllele& a, const CandAllele& b) {
                return a.count > b.count;
            });
            if (cands.size() > 4) cands.resize(4);

            // Suppress weak shadow indel inside previous called indel's repeat window
            if (p <= last_called_active_end && (cands[0].count * 3 <= last_called_count || (cands[0].count == 1 && last_called_count >= 2))) {
                it = indel_counts.erase(it);
                continue;
            }
            uint32_t hp_len = compute_hp_len(ref, p);
            if (cands[0].is_ins && !cands[0].ins_seq.empty()) {
                char ins0 = cands[0].ins_seq[0];
                char r0 = (p < ref.size()) ? ref[p] : 'N';
                char r1 = (p + 1 < ref.size()) ? ref[p + 1] : 'N';
                if (ins0 != r0 && ins0 != r1) hp_len = 1;
            }

            // Look ahead 1..4bp: if a stronger indel or homopolymer-anchored equivalent is within 4bp, skip pre-echo
            bool skip_pre_echo = false;
            auto nit = std::next(it);
            while (nit != indel_counts.end() && nit->first <= p + 4) {
                uint32_t n_tot = 0;
                uint16_t n_max = 0;
                for (const auto& kv : nit->second) {
                    n_tot += kv.second.count;
                    if (kv.second.count > n_max) n_max = kv.second.count;
                }
                if (n_max >= cands[0].count * 3 || n_tot >= total_indel_reads * 3 || (cands[0].count == 1 && n_tot >= 2)) {
                    skip_pre_echo = true;
                    break;
                }
                if (nit->first == p + 1) {
                    if (!cands[0].is_ins) {
                        for (const auto& kv : nit->second) {
                            if (kv.first[0] == 'D') {
                                uint32_t d2 = (uint32_t)std::stoul(kv.first.substr(2));
                                if (p + cands[0].del_len == nit->first + d2 && kv.second.count > cands[0].count) {
                                    skip_pre_echo = true;
                                    break;
                                }
                            }
                        }
                    }
                    if (!skip_pre_echo && n_tot >= cands[0].count && compute_hp_len(ref, p + 1) >= 6 && hp_len <= 2) {
                        skip_pre_echo = true;
                    }
                    if (skip_pre_echo) break;
                }
                ++nit;
            }
            if (skip_pre_echo) {
                it = indel_counts.erase(it);
                continue;
            }

            uint16_t loc_depth = sites[p].depth;
            uint16_t min_cnt = (loc_depth <= 13) ? 1 : 2;
            if (platform == PL_ONT && hp_len >= 5) {
                min_cnt = std::max<uint16_t>(3, loc_depth / 5);
            } else if (platform == PL_ILLUMINA && hp_len >= 12 && cands[0].is_ins && cands[0].ins_seq.size() == 1) {
                min_cnt = 2;
            }

            if (cands.empty() || cands[0].count < min_cnt) {
                it = indel_counts.erase(it);
                continue;
            }
            uint16_t min_c2 = (loc_depth <= 15) ? 1 : 2;
            size_t keep_k = 1;
            for (size_t k = 1; k < cands.size() && keep_k < 4; ++k) {
                if (cands[k].count >= min_c2 && cands[k].count * 6 >= cands[0].count) {
                    cands[keep_k++] = cands[k];
                }
            }
            cands.resize(keep_k);

            uint32_t max_del_cand = 0;
            uint32_t max_ins_lcp = 0;
            for (const auto& c : cands) {
                if (!c.is_ins && c.del_len > max_del_cand) max_del_cand = c.del_len;
                if (c.is_ins) {
                    uint32_t lcp = 0;
                    while (lcp < c.ins_seq.size() && p + 1 + lcp < ref.size() && c.ins_seq[lcp] == ref[p + 1 + lcp]) {
                        lcp++;
                    }
                    if (lcp > max_ins_lcp) max_ins_lcp = lcp;
                }
            }
            uint32_t active_end = compute_active_end(ref, p, std::max(max_del_cand, max_ins_lcp + 2));
            uint32_t win_start = (p > 25) ? (p - 25) : 0;
            uint32_t win_end = std::min((uint32_t)ref.size(), active_end + 35);

            // Build haplotypes H_0 (ref) and H_1..H_K on [win_start, win_end)
            int K = (int)cands.size();
            std::vector<std::string> haps(K + 1);
            std::vector<int> delta_len(K + 1, 0);
            haps[0] = ref.substr(win_start, win_end - win_start);
            for (int k = 0; k < K; ++k) {
                if (cands[k].is_ins) {
                    delta_len[k + 1] = (int)cands[k].ins_seq.size();
                    haps[k + 1] = ref.substr(win_start, p + 1 - win_start)
                                + cands[k].ins_seq
                                + ref.substr(p + 1, win_end - (p + 1));
                } else {
                    uint32_t d = cands[k].del_len;
                    delta_len[k + 1] = -(int)d;
                    uint32_t r_after = std::min((uint32_t)ref.size(), p + 1 + d);
                    uint32_t r_tail_end = std::min((uint32_t)ref.size(), win_end + d);
                    haps[k + 1] = ref.substr(win_start, p + 1 - win_start)
                                + ref.substr(r_after, r_tail_end - r_after);
                }
            }

            int32_t max_read_span = (platform == PL_ILLUMINA) ? 200 : ((platform == PL_PACBIO) ? 50000 : 550000);
            int32_t search_start = (int32_t)win_start - max_read_span;
            auto rit = std::lower_bound(batch_reads.begin(), batch_reads.end(), search_start,
                [](const BamReadView& rv, int32_t val) { return rv.pos0 < val; });

            std::vector<std::vector<double>> read_lls;
            for (; rit != batch_reads.end() && rit->pos0 <= (int32_t)active_end + 5; ++rit) {
                if (rit->end0 < (int32_t)p - 2) continue;

                int32_t r_cur = rit->pos0;
                int32_t q_cur = 0;
                int32_t r_left = -1, q_left = -1;
                int32_t r_right = -1, q_right = -1;

                int32_t target_left = std::max((int32_t)win_start, (int32_t)p - 8);
                int32_t target_right = std::min((int32_t)win_end - 1, (int32_t)active_end + 8);
                bool has_clean_indel = (rit->n_cigar > 1 && rit->left_clip == 0 && rit->right_clip == 0 && loc_depth <= 13);
                int32_t left_margin = has_clean_indel ? 0 : ((int32_t)rit->left_clip + 5);
                int32_t right_margin = has_clean_indel ? 1 : ((int32_t)rit->right_clip + 5);

                for (uint32_t ci = 0; ci < rit->n_cigar; ++ci) {
                    if (r_cur >= (int32_t)win_end) break;
                    uint32_t op = rit->cigars[ci] & 0xF;
                    uint32_t len = rit->cigars[ci] >> 4;
                    if (op == 0 || op == 7 || op == 8) {
                        if (r_cur + (int32_t)len > (int32_t)win_start) {
                            uint32_t m_start = (r_cur < (int32_t)win_start) ? (uint32_t)((int32_t)win_start - r_cur) : 0;
                            uint32_t m_end = std::min(len, (uint32_t)((int32_t)win_end - r_cur));
                            for (uint32_t m = m_start; m < m_end; ++m) {
                                int32_t rp = r_cur + (int32_t)m;
                                int32_t qp = q_cur + (int32_t)m;
                                if (rp <= (int32_t)p - 3 && qp >= left_margin) {
                                    if (r_left == -1 || rp <= target_left) {
                                        r_left = rp;
                                        q_left = qp;
                                    }
                                }
                                if (rp >= (int32_t)active_end + 3 && qp + right_margin < rit->l_seq) {
                                    if (r_right == -1 || (r_right < target_right && rp <= target_right)) {
                                        r_right = rp;
                                        q_right = qp;
                                    }
                                }
                            }
                        }
                        r_cur += len;
                        q_cur += len;
                    } else if (op == 1 || op == 4) {
                        q_cur += len;
                    } else if (op == 2 || op == 3) {
                        r_cur += len;
                    }
                }

                auto normalize_lls = [&](std::vector<double>& lls, double max_ll) {
                    for (int k = 0; k <= K; ++k) {
                        double floor_val = (k == 0) ? -3.6 : ((lls[0] == max_ll) ? -2.3 : -3.2);
                        lls[k] = std::max(floor_val, lls[k] - max_ll);
                    }
                };
                double clip_min_ll = (loc_depth <= 13) ? -2.6 : -1.0;

                if (r_left != -1 && r_right != -1 && q_right > q_left) {
                    int sub_len = q_right - q_left;
                    std::string sub_seq(sub_len, 'N');
                    for (int m = 0; m < sub_len; ++m) sub_seq[m] = get_bam_base(rit->seq_ptr, q_left + m);
                    const uint8_t* sub_qual = rit->qual_ptr + q_left;

                    std::vector<double> lls(K + 1, 0.0);
                    double max_ll = -1e9;
                    for (int k = 0; k <= K; ++k) {
                        int h_start = r_left - (int32_t)win_start;
                        int h_len = (r_right - r_left) + delta_len[k];
                        if (h_start >= 0 && h_len > 0 && h_start + h_len <= (int)haps[k].size()) {
                            lls[k] = score_anchored_segment(sub_seq.data(), sub_qual, sub_len, haps[k].data() + h_start, h_len, platform, hp_len, true);
                        } else {
                            lls[k] = -10.0;
                        }
                        if (lls[k] > max_ll) max_ll = lls[k];
                    }
                    normalize_lls(lls, max_ll);
                    read_lls.push_back(std::move(lls));
                } else if (r_left != -1 && rit->right_clip > 0 && rit->end0 >= (int32_t)p - 2 && rit->end0 <= (int32_t)active_end + 8) {
                    int sub_len = rit->l_seq - q_left;
                    if (sub_len >= 6 && sub_len <= 100) {
                        std::string sub_seq(sub_len, 'N');
                        for (int m = 0; m < sub_len; ++m) sub_seq[m] = get_bam_base(rit->seq_ptr, q_left + m);
                        const uint8_t* sub_qual = rit->qual_ptr + q_left;

                        std::vector<double> lls(K + 1, 0.0);
                        double max_ll = -1e9;
                        for (int k = 0; k <= K; ++k) {
                            int h_start = r_left - (int32_t)win_start;
                            if (h_start >= 0 && h_start + sub_len <= (int)haps[k].size()) {
                                lls[k] = score_anchored_segment(sub_seq.data(), sub_qual, sub_len, haps[k].data() + h_start, sub_len, platform, hp_len, false);
                            } else {
                                lls[k] = -10.0;
                            }
                            if (lls[k] > max_ll) max_ll = lls[k];
                        }
                        if (max_ll >= clip_min_ll) {
                            normalize_lls(lls, max_ll);
                            read_lls.push_back(std::move(lls));
                        }
                    }
                } else if (r_right != -1 && rit->left_clip > 0 && rit->pos0 >= (int32_t)p - 8 && rit->pos0 <= (int32_t)active_end + 2) {
                    int sub_len = q_right;
                    if (sub_len >= 6 && sub_len <= 100) {
                        std::string sub_seq(sub_len, 'N');
                        for (int m = 0; m < sub_len; ++m) sub_seq[m] = get_bam_base(rit->seq_ptr, m);
                        const uint8_t* sub_qual = rit->qual_ptr;

                        std::vector<double> lls(K + 1, 0.0);
                        double max_ll = -1e9;
                        for (int k = 0; k <= K; ++k) {
                            int h_end = (r_right - (int32_t)win_start) + delta_len[k];
                            int h_start = h_end - sub_len;
                            if (h_start >= 0 && h_end <= (int)haps[k].size()) {
                                lls[k] = score_anchored_segment(sub_seq.data(), sub_qual, sub_len, haps[k].data() + h_start, sub_len, platform, hp_len, false);
                            } else {
                                lls[k] = -10.0;
                            }
                            if (lls[k] > max_ll) max_ll = lls[k];
                        }
                        if (max_ll >= clip_min_ll) {
                            normalize_lls(lls, max_ll);
                            read_lls.push_back(std::move(lls));
                        }
                    }
                }
            }

            if (!read_lls.empty()) {
                // Evaluate diploid genotypes (g1, g2) for 0 <= g1 <= g2 <= K
                double best_post = -1e18;
                int best_g1 = 0, best_g2 = 0;
                double post_00 = 0.0;

                for (int g1 = 0; g1 <= K; ++g1) {
                    for (int g2 = g1; g2 <= K; ++g2) {
                        double ll = 0.0;
                        for (const auto& rll : read_lls) {
                            if (g1 == g2) {
                                ll += rll[g1];
                            } else {
                                double a = rll[g1], b = rll[g2];
                                double m = std::max(a, b);
                                ll += m + std::log10(0.5 * std::pow(10.0, a - m) + 0.5 * std::pow(10.0, b - m));
                            }
                        }
                        double prior = 0.0;
                        if (g1 == 0 && g2 == 0) prior = 0.0;
                        else if (g1 == 0 && g2 > 0) prior = (loc_depth <= 13) ? -1.8 : -2.2;
                        else if (g1 == g2 && g1 > 0) prior = (loc_depth <= 13) ? -2.2 : -2.5;
                        else prior = (loc_depth <= 13) ? -2.4 : -2.8; // multiallelic 1/2 prior

                        double post = ll + prior;
                        if (g1 == 0 && g2 == 0) post_00 = post;
                        if (post > best_post) {
                            best_post = post;
                            best_g1 = g1;
                            best_g2 = g2;
                        }
                    }
                }

                double qual = 10.0 * (best_post - post_00);
                double min_qual = (platform == PL_ONT && hp_len >= 5) ? 14.0 : ((loc_depth <= 13) ? 8.0 : 12.0);
                if ((best_g1 > 0 || best_g2 > 0) && qual >= min_qual) {
                    // Format biallelic or multiallelic indel record at p
                    std::vector<int> active_idxs;
                    if (best_g1 > 0) active_idxs.push_back(best_g1 - 1);
                    if (best_g2 > 0 && best_g2 != best_g1) active_idxs.push_back(best_g2 - 1);

                    // Additional check for 1/2: require second allele to have at least 2 CIGAR reads (or 1 at low depth)
                    if (active_idxs.size() == 2) {
                        uint16_t c1 = cands[active_idxs[0]].count;
                        uint16_t c2 = cands[active_idxs[1]].count;
                        uint16_t min_c2 = (loc_depth <= 15) ? 1 : 2;
                        if (c2 < min_c2 || c2 * 6 < c1) {
                            active_idxs.pop_back();
                            best_g1 = 0;
                            best_g2 = 1;
                        }
                    }

                    uint32_t max_del = 0;
                    for (int idx : active_idxs) {
                        if (!cands[idx].is_ins && cands[idx].del_len > max_del) {
                            max_del = cands[idx].del_len;
                        }
                    }
                    if (p + 1 + max_del <= ref.size()) {
                        std::string ref_allele = ref.substr(p, 1 + max_del);
                        std::string alt_str;
                        for (size_t ai = 0; ai < active_idxs.size(); ++ai) {
                            int idx = active_idxs[ai];
                            std::string alt_a;
                            if (cands[idx].is_ins) {
                                alt_a = ref.substr(p, 1) + cands[idx].ins_seq + ref.substr(p + 1, max_del);
                            } else {
                                uint32_t d = cands[idx].del_len;
                                alt_a = ref.substr(p, 1) + ref.substr(p + 1 + d, max_del - d);
                            }
                            if (ai > 0) alt_str += ",";
                            alt_str += alt_a;
                        }
                        std::string gt_str;
                        if (active_idxs.size() == 2) {
                            gt_str = "1/2";
                        } else if (best_g1 == best_g2) {
                            gt_str = "1/1";
                        } else {
                            gt_str = "0/1";
                        }
                        all_calls.push_back({p, ref_allele, alt_str, std::min(999.0, qual), gt_str});
                        last_called_active_end = active_end;
                        last_called_count = cands[0].count;

                        // Mark deleted bases and near-indel bases
                        if (active_idxs.size() == 2 || best_g1 == best_g2) {
                            deleted_mask[p] = 1;
                        }
                        if (max_del > 0) {
                            for (uint32_t dp = p + 1; dp <= p + max_del + 1 && dp < ref.size(); ++dp) {
                                deleted_mask[dp] = 1;
                            }
                        }
                        uint32_t m_start = (p > 3) ? (p - 3) : 0;
                        uint32_t m_end = std::min((uint32_t)ref.size() - 1, active_end + 3);
                        for (uint32_t dp = m_start; dp <= m_end; ++dp) {
                            near_indel_mask[dp] = 1;
                        }
                    }
                }
            }
            it = indel_counts.erase(it);
        }

        // Preserve reads overlapping >= safe_indel_end - 50 for the next batch
        std::vector<OwnedBamRead> next_carried;
        if (!is_last_batch) {
            int32_t keep_end0 = safe_indel_end - 50;
            for (const auto& rv : batch_reads) {
                if (rv.end0 >= keep_end0) {
                    OwnedBamRead obr;
                    obr.pos0 = rv.pos0;
                    obr.end0 = rv.end0;
                    obr.mapq = rv.mapq;
                    obr.flag = rv.flag;
                    obr.l_seq = rv.l_seq;
                    obr.left_clip = rv.left_clip;
                    obr.right_clip = rv.right_clip;
                    obr.cigars.assign(rv.cigars, rv.cigars + rv.n_cigar);
                    size_t seq_bytes = (rv.l_seq + 1) >> 1;
                    obr.seq.assign(rv.seq_ptr, rv.seq_ptr + seq_bytes);
                    obr.qual.assign(rv.qual_ptr, rv.qual_ptr + rv.l_seq);
                    next_carried.push_back(std::move(obr));
                }
            }
        }
        carried_reads = std::move(next_carried);

        flushed_up_to = safe_indel_end;
        if (rpos < chunk_buf.size()) {
            carry_buf.assign(chunk_buf.begin() + rpos, chunk_buf.end());
        }
    }

    // Compute average non-zero coverage depth across covered sites
    double avg_depth = 30.0;
    if (min_seen_pos <= max_seen_pos) {
        uint64_t sum_d = 0, cnt_d = 0;
        uint32_t sp = (uint32_t)std::max(0, min_seen_pos);
        uint32_t ep = (uint32_t)std::min((int32_t)ref.size(), max_seen_pos + 1);
        for (uint32_t p = sp; p < ep; p += 16) {
            if (sites[p].depth > 0) {
                sum_d += sites[p].depth;
                cnt_d++;
            }
        }
        if (cnt_d > 100) avg_depth = (double)sum_d / (double)cnt_d;
    }

    // Now genotype SNVs across [min_seen_pos, max_seen_pos]
    if (min_seen_pos <= max_seen_pos) {
        uint32_t start_p = (uint32_t)std::max(0, min_seen_pos);
        uint32_t end_p = (uint32_t)std::min((int32_t)ref.size(), max_seen_pos + 1);
        bool ignore_tips_globally = (avg_depth > 16.0);
        for (uint32_t p = start_p; p < end_p; ++p) {
            if (deleted_mask[p]) continue;
            const auto& s = sites[p];
            if (s.depth < 2) continue;
            int ref_idx = base_to_idx(ref[p]);
            if (ref_idx < 0) continue;

            bool drop_tips = ignore_tips_globally || (near_indel_mask[p] != 0);

            // Find top 2 non-reference bases
            int alt1 = -1, alt2 = -1;
            uint16_t cnt1 = 0, cnt2 = 0;
            for (int b = 0; b < 4; ++b) {
                if (b == ref_idx) continue;
                uint16_t bc = s.base_cnt[b];
                if (drop_tips && s.tip_cnt[b] > 0) {
                    bc = (bc > s.tip_cnt[b]) ? (bc - s.tip_cnt[b]) : 0;
                }
                if (bc > cnt1) {
                    alt2 = alt1; cnt2 = cnt1;
                    alt1 = b; cnt1 = bc;
                } else if (bc > cnt2) {
                    alt2 = b; cnt2 = bc;
                }
            }
            if (alt1 < 0 || cnt1 < 2) continue;
            uint16_t hq1 = s.hq_cnt[alt1];
            if (drop_tips && s.tip_cnt[alt1] > 0) {
                hq1 = (hq1 > s.tip_cnt[alt1]) ? (hq1 - s.tip_cnt[alt1]) : 0;
            }
            if (platform == PL_ILLUMINA && hq1 == 0) continue;

            uint16_t ref_cnt = s.base_cnt[ref_idx];
            if (ref_cnt >= 6) {
                double mean_mq_ref = (double)s.mapq_sum[ref_idx] / (double)ref_cnt;
                double mean_mq_alt = (double)s.mapq_sum[alt1] / (double)s.base_cnt[alt1];
                if (mean_mq_ref >= 50.0 && mean_mq_alt < 25.0) continue;
            }

            double q_alt1 = (double)s.qual_sum[alt1];
            if (drop_tips && s.tip_cnt[alt1] > 0) {
                q_alt1 = std::max(0.0, q_alt1 - 26.0 * s.tip_cnt[alt1]);
            }
            double q_alt2 = (alt2 >= 0) ? (double)s.qual_sum[alt2] : 0.0;
            if (alt2 >= 0 && drop_tips && s.tip_cnt[alt2] > 0) {
                q_alt2 = std::max(0.0, q_alt2 - 26.0 * s.tip_cnt[alt2]);
            }
            double zq_ref = (double)s.zyg_qual_sum[ref_idx];

            double ll_00 = -0.1 * (q_alt1 + q_alt2);
            double ll_01 = -0.30103 * (ref_cnt + cnt1) - 0.1 * q_alt2;
            double ll_11 = -0.1 * zq_ref - 0.1 * q_alt2;
            uint16_t min_c2 = (s.depth <= 14) ? 2 : 3;
            double ll_12 = (alt2 >= 0 && cnt2 >= min_c2 && s.hq_cnt[alt2] >= 1)
                         ? (-0.30103 * (cnt1 + cnt2) - 0.1 * zq_ref)
                         : -1e9;

            double prior_het = (avg_depth <= 16.0 && hq1 >= 2) ? -1.4 : -2.6;
            double prior_hom = (avg_depth <= 16.0 && hq1 >= 2) ? -1.9 : -3.0;

            double post_00 = ll_00;
            double post_01 = ll_01 + prior_het;
            double post_11 = ll_11 + prior_hom;
            double post_12 = ll_12 - 4.2;

            double best_alt_post = std::max({post_01, post_11, post_12});
            double min_post_diff = (avg_depth <= 16.0 && hq1 >= 2) ? 0.75 : 1.5;
            if (best_alt_post > post_00 + min_post_diff) {
                double qual = std::min(999.0, 10.0 * (best_alt_post - post_00));
                std::string r_str(1, ref[p]);
                std::string a_str;
                std::string gt_str;
                if (post_12 >= post_01 && post_12 >= post_11) {
                    a_str = std::string(1, IDX_TO_BASE[alt1]) + "," + std::string(1, IDX_TO_BASE[alt2]);
                    gt_str = "1/2";
                } else if (post_11 > post_01) {
                    a_str = std::string(1, IDX_TO_BASE[alt1]);
                    gt_str = "1/1";
                } else {
                    a_str = std::string(1, IDX_TO_BASE[alt1]);
                    gt_str = "0/1";
                }
                all_calls.push_back({p, r_str, a_str, qual, gt_str});
            }
        }
    }

    std::stable_sort(all_calls.begin(), all_calls.end(), [](const CalledVar& a, const CalledVar& b) {
        return a.pos0 < b.pos0;
    });

    for (const auto& cv : all_calls) {
        std::fprintf(out, "chr20\t%u\t.\t%s\t%s\t%.1f\tPASS\t.\tGT\t%s\n",
                     cv.pos0 + 1, cv.ref_allele.c_str(), cv.alt_allele.c_str(), cv.qual, cv.gt.c_str());
    }

    std::fclose(out);
    munmap((void*)bam_map, bam_size);
    close(fd);
    return 0;
}
