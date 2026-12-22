// Read a gzip FASTA, emit per-chromosome unsigned LEB128 CpG position deltas,
// then decode every shard and compare all coordinates to a second motif traversal.
#include <zlib.h>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;

void check_chromosome(const fs::path& file, const std::string& sequence, uint32_t count) {
    gzFile input = gzopen(file.c_str(), "rb");
    if (!input) throw std::runtime_error("cannot open " + file.string());
    gzbuffer(input, 1 << 18);
    uint64_t coordinate = 0;
    uint32_t seen = 0;
    size_t expected = sequence.find("CG");
    for (;;) {
        int ch = gzgetc(input);
        if (ch < 0) break;
        uint64_t delta = 0;
        unsigned shift = 0;
        for (;;) {
            if (shift >= 35) throw std::runtime_error("overlong varint");
            delta |= static_cast<uint64_t>(ch & 127) << shift;
            if (ch < 128) break;
            shift += 7;
            ch = gzgetc(input);
            if (ch < 0) throw std::runtime_error("truncated varint");
        }
        coordinate += delta;
        if (expected == std::string::npos || coordinate != expected)
            throw std::runtime_error("CpG coordinate mismatch: " + file.string());
        ++seen;
        expected = sequence.find("CG", expected + 2);
    }
    if (!gzeof(input) || gzclose(input) != Z_OK || expected != std::string::npos || seen != count)
        throw std::runtime_error("incomplete sequence/index comparison");
}

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::runtime_error("usage: cpg_pack hg38|mm10 assembly.fa.gz output-directory");
        const std::string assembly(argv[1]);
        if (assembly != "hg38" && assembly != "mm10") throw std::runtime_error("unknown assembly");
        std::set<std::string> wanted{"chrX", "chrY"}, completed;
        for (int i = 1; i <= (assembly == "hg38" ? 22 : 19); ++i)
            wanted.insert("chr" + std::to_string(i));
        fs::path out(argv[3]);
        fs::create_directories(out);
        std::ofstream stats(out / "chromosome_stats.tsv");
        if (!stats) throw std::runtime_error("cannot open statistics");
        stats << "chrom\tlength\tcpg\n";
        gzFile fasta = gzopen(argv[2], "rb");
        if (!fasta) throw std::runtime_error("cannot open FASTA");
        gzbuffer(fasta, 1 << 20);
        std::string chrom, sequence;
        uint32_t previous = 0, count = 0;
        gzFile shard = nullptr;
        auto finish = [&]() {
            if (!shard) return;
            if (gzclose(shard) != Z_OK) throw std::runtime_error("failed to finalize shard");
            shard = nullptr;
            check_chromosome(out / (chrom + ".bin.gz"), sequence, count);
            stats << chrom << '\t' << sequence.size() << '\t' << count << std::endl;
            completed.insert(chrom);
        };
        char buffer[65536];
        while (gzgets(fasta, buffer, sizeof(buffer))) {
            if (buffer[0] == '>') {
                finish();
                std::string header(buffer + 1);
                chrom = header.substr(0, header.find_first_of(" \t\r\n"));
                if (!wanted.count(chrom)) continue;
                if (completed.count(chrom)) throw std::runtime_error("duplicate chromosome");
                sequence.clear(); previous = 0; count = 0;
                shard = gzopen((out / (chrom + ".bin.gz")).c_str(), "wb6");
                if (!shard) throw std::runtime_error("cannot create shard");
                gzbuffer(shard, 1 << 18);
                continue;
            }
            if (!shard) continue;
            for (const char* q = buffer; *q; ++q) {
                if (*q == '\r' || *q == '\n' || *q == ' ' || *q == '\t') continue;
                const char base = (*q >= 'a' && *q <= 'z') ? static_cast<char>(*q - 'a' + 'A') : *q;
                if (base == 'G' && !sequence.empty() && sequence.back() == 'C') {
                    const uint32_t pos = static_cast<uint32_t>(sequence.size() - 1);
                    uint32_t delta = pos - previous;
                    unsigned char bytes[5]; unsigned n = 0;
                    while (delta >= 128) {
                        bytes[n++] = static_cast<unsigned char>((delta & 127) | 128);
                        delta >>= 7;
                    }
                    bytes[n++] = static_cast<unsigned char>(delta);
                    if (gzwrite(shard, bytes, n) != static_cast<int>(n))
                        throw std::runtime_error("shard write failed");
                    previous = pos; ++count;
                }
                sequence += base;
            }
        }
        finish();
        if (!gzeof(fasta) || gzclose(fasta) != Z_OK || wanted != completed || !stats)
            throw std::runtime_error("incomplete or corrupt assembly");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n'; return 1;
    }
    return 0;
}
