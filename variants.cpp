#include "variants.h"

#include "dna_utils.h"
#include "stats.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>

namespace {

void applyFilter(Variant& v, const VariantParams& params) {
    if (v.depth < params.minDepth)
        v.filter = "LowDepth";
    else if (v.fraction >= params.passFraction)
        v.filter = "PASS";
    else if (v.fraction >= params.mixedFraction)
        v.filter = "Mixed";
    else
        v.filter = "LowSupport";
}

std::string orNone(const std::string& allele) { return allele.empty() ? "-" : allele; }

std::vector<std::string> splitTabs(const std::string& line) {
    std::vector<std::string> fields;
    std::size_t start = 0;
    for (;;) {
        const std::size_t tab = line.find('\t', start);
        if (tab == std::string::npos) {
            fields.push_back(line.substr(start));
            return fields;
        }
        fields.push_back(line.substr(start, tab - start));
        start = tab + 1;
    }
}

}  // namespace

const char* variantTypeName(VariantType type) {
    switch (type) {
    case VariantType::SNP: return "SNP";
    case VariantType::Insertion: return "INS";
    default: return "DEL";
    }
}

void leftNormalize(const std::string& reference, Variant& v) {
    if (v.type == VariantType::Insertion) {
        std::string& s = v.alt;
        while (v.pos > 0 && !s.empty() && reference[static_cast<std::size_t>(v.pos - 1)] == s.back()) {
            s.insert(s.begin(), s.back());
            s.pop_back();
            --v.pos;
        }
    } else if (v.type == VariantType::Deletion) {
        const std::int32_t length = static_cast<std::int32_t>(v.ref.size());
        while (v.pos > 0 && length > 0 &&
               reference[static_cast<std::size_t>(v.pos - 1)] == reference[static_cast<std::size_t>(v.pos + length - 1)])
            --v.pos;
        v.ref = reference.substr(static_cast<std::size_t>(v.pos), static_cast<std::size_t>(length));
    }
}

void sortAndDeduplicate(std::vector<Variant>& variants) {
    std::sort(variants.begin(), variants.end(), [](const Variant& a, const Variant& b) {
        if (a.refIndex != b.refIndex) return a.refIndex < b.refIndex;
        if (a.pos != b.pos) return a.pos < b.pos;
        if (a.type != b.type) return a.type < b.type;
        if (a.ref != b.ref) return a.ref < b.ref;
        if (a.alt != b.alt) return a.alt < b.alt;
        return a.depth > b.depth;   // nga dublikatat mbahet ai me mbulim më të madh
    });
    std::vector<Variant> unique;
    unique.reserve(variants.size());
    for (Variant& v : variants) {
        if (!unique.empty()) {
            const Variant& last = unique.back();
            if (last.refIndex == v.refIndex && last.pos == v.pos && last.type == v.type && last.ref == v.ref &&
                last.alt == v.alt)
                continue;
        }
        unique.push_back(std::move(v));
    }
    variants.swap(unique);
}

void callVariants(const std::vector<Read>& reference, const std::vector<std::string>& contigs,
                  const std::vector<std::string>& contigNames, const PolishResult* polish,
                  const VariantParams& params, VariantReport& report) {
    Timer timer;
    report = VariantReport();
    const int threads = resolveThreadCount(params.threads);
    std::vector<const std::string*> targets;
    for (const Read& r : reference) {
        targets.push_back(&r.seq);
        report.referenceLength += r.seq.size();
    }
    SequenceMapper mapper;
    mapper.build(targets, params.mapper, threads);
    report.blocks.assign(contigs.size(), std::vector<AlignmentBlock>());
    std::vector<std::uint64_t> cells(contigs.size(), 0);
    parallelFor(contigs.size(), threads, [&](std::size_t c, int) {
        report.blocks[c] = mapper.alignLong(contigs[c], &cells[c]);
    });
    for (std::uint64_t value : cells) report.dpCells += value;

    // Vendet e përziera (aleli i dytë i fortë) për çdo contig.
    std::vector<std::map<std::int32_t, const MixedSite*>> mixedByContig(contigs.size());
    if (polish != nullptr)
        for (const MixedSite& site : polish->mixedSites)
            if (site.contig < contigs.size()) mixedByContig[site.contig][site.pos] = &site;

    std::vector<std::vector<std::pair<int, int>>> coveredIntervals(reference.size());
    for (std::uint32_t c = 0; c < contigs.size(); ++c) {
        const std::string& contig = contigs[c];
        const int m = static_cast<int>(contig.size());
        const std::vector<SiteSupport>* support =
            (polish != nullptr && c < polish->support.size()) ? &polish->support[c] : nullptr;
        for (const AlignmentBlock& block : report.blocks[c]) {
            const std::string& R = reference[block.target].seq;
            const std::string q = block.reverse ? reverseComplement(contig) : contig;
            coveredIntervals[block.target].emplace_back(block.tStart, block.tEnd);
            report.alignedColumns += block.ops.size();
            report.alignedMatches += static_cast<std::size_t>(block.matches);
            auto forward = [&](int oriented) { return block.reverse ? m - 1 - oriented : oriented; };
            auto siteAt = [&](int oriented, int& depth, int& supporting) {
                const int p = forward(std::max(0, std::min(m - 1, oriented)));
                if (support == nullptr) {
                    depth = 0;
                    supporting = 0;
                    return;
                }
                depth = (*support)[static_cast<std::size_t>(p)].depth;
                supporting = (*support)[static_cast<std::size_t>(p)].support;
            };
            // Reads që kanë baza shtesë te boshllëku para pozicionit të orientuar 'gap'
            // (dritare +-2, sepse inserimet në reads mund të vendosen paksa ndryshe).
            auto insertionsNear = [&](int gap) {
                if (support == nullptr) return 0;
                const int forwardGap = block.reverse ? m - gap : gap;
                int count = 0;
                for (int x = std::max(0, forwardGap - 2); x <= std::min(m - 1, forwardGap + 2); ++x)
                    count += (*support)[static_cast<std::size_t>(x)].insertionsBefore;
                return count;
            };
            int i = block.qStart;
            int j = block.tStart;
            const std::string& ops = block.ops;
            for (std::size_t o = 0; o < ops.size();) {
                const char op = ops[o];
                if (op == 'M') {
                    const auto found = mixedByContig[c].find(forward(i));
                    if (found != mixedByContig[c].end() && found->second->alt != '-') {
                        const MixedSite& site = *found->second;
                        Variant v;
                        v.refIndex = static_cast<std::int32_t>(block.target);
                        v.chrom = reference[block.target].name;
                        v.pos = j;
                        v.type = VariantType::SNP;
                        v.ref = std::string(1, R[static_cast<std::size_t>(j)]);
                        v.alt = std::string(1, block.reverse ? complementBase(site.alt) : site.alt);
                        v.contig = contigNames[c];
                        v.contigPos = site.pos;
                        v.depth = site.depth;
                        v.support = site.altCount;
                        v.fraction = site.depth > 0 ? static_cast<double>(site.altCount) / site.depth : 0.0;
                        v.filter = v.depth < params.minDepth ? "LowDepth" : "Mixed";
                        report.variants.push_back(v);
                    }
                    ++i;
                    ++j;
                    ++o;
                } else if (op == 'X') {
                    const char base = q[static_cast<std::size_t>(i)];
                    const char refBase = R[static_cast<std::size_t>(j)];
                    if (base != 'N' && refBase != 'N') {
                        Variant v;
                        v.refIndex = static_cast<std::int32_t>(block.target);
                        v.chrom = reference[block.target].name;
                        v.pos = j;
                        v.type = VariantType::SNP;
                        v.ref = std::string(1, refBase);
                        v.alt = std::string(1, base);
                        v.contig = contigNames[c];
                        v.contigPos = forward(i);
                        siteAt(i, v.depth, v.support);
                        v.fraction = v.depth > 0 ? static_cast<double>(v.support) / v.depth : 0.0;
                        applyFilter(v, params);
                        report.variants.push_back(v);
                    }
                    ++i;
                    ++j;
                    ++o;
                } else if (op == 'I') {
                    Variant v;
                    v.refIndex = static_cast<std::int32_t>(block.target);
                    v.chrom = reference[block.target].name;
                    v.pos = j;
                    v.type = VariantType::Insertion;
                    v.contig = contigNames[c];
                    v.contigPos = forward(i);
                    int depth = 1 << 30;
                    int supporting = 1 << 30;
                    while (o < ops.size() && ops[o] == 'I') {
                        v.alt += q[static_cast<std::size_t>(i)];
                        int d = 0, s = 0;
                        siteAt(i, d, s);
                        depth = std::min(depth, d);
                        supporting = std::min(supporting, s);
                        ++i;
                        ++o;
                    }
                    v.depth = depth;
                    v.support = supporting;
                    v.fraction = v.depth > 0 ? static_cast<double>(v.support) / v.depth : 0.0;
                    applyFilter(v, params);
                    leftNormalize(R, v);
                    report.variants.push_back(v);
                } else {   // 'D'
                    Variant v;
                    v.refIndex = static_cast<std::int32_t>(block.target);
                    v.chrom = reference[block.target].name;
                    v.pos = j;
                    v.type = VariantType::Deletion;
                    v.contig = contigNames[c];
                    v.contigPos = forward(i);
                    while (o < ops.size() && ops[o] == 'D') {
                        v.ref += R[static_cast<std::size_t>(j)];
                        ++j;
                        ++o;
                    }
                    // Mbështetja e fshirjes: reads që i kalojnë skajet pa pasur bazat e fshira.
                    int d1 = 0, s1 = 0, d2 = 0, s2 = 0;
                    siteAt(i - 1, d1, s1);
                    siteAt(i, d2, s2);
                    v.depth = std::min(d1, d2);
                    v.support = std::max(0, v.depth - insertionsNear(i));
                    v.fraction = v.depth > 0 ? static_cast<double>(v.support) / v.depth : 0.0;
                    applyFilter(v, params);
                    leftNormalize(R, v);
                    report.variants.push_back(v);
                }
            }
        }
    }
    sortAndDeduplicate(report.variants);
    for (const Variant& v : report.variants) {
        if (v.filter == "PASS") ++report.passCount;
        if (v.type == VariantType::SNP) ++report.snpCount;
        else if (v.type == VariantType::Insertion) ++report.insertionCount;
        else ++report.deletionCount;
    }
    // Bazat e mbuluara: bashkimi i intervaleve për çdo sekuencë reference.
    for (auto& intervals : coveredIntervals) {
        std::sort(intervals.begin(), intervals.end());
        int currentStart = -1;
        int currentEnd = -1;
        for (const auto& interval : intervals) {
            if (interval.first > currentEnd) {
                if (currentEnd > currentStart) report.referenceCovered += static_cast<std::size_t>(currentEnd - currentStart);
                currentStart = interval.first;
                currentEnd = interval.second;
            } else {
                currentEnd = std::max(currentEnd, interval.second);
            }
        }
        if (currentEnd > currentStart) report.referenceCovered += static_cast<std::size_t>(currentEnd - currentStart);
    }
    report.seconds = timer.seconds();
}

std::string formatVariantsTsv(const std::vector<Variant>& variants) {
    std::ostringstream out;
    out << "#chrom\tpos\ttype\tref\talt\tlength\tdepth\tsupport\tfraction\tfilter\tcontig\tcontig_pos\n";
    char fraction[32];
    for (const Variant& v : variants) {
        const int position = v.type == VariantType::Insertion ? v.pos : v.pos + 1;
        const std::size_t length = v.type == VariantType::Deletion ? v.ref.size() : v.alt.size();
        std::snprintf(fraction, sizeof(fraction), "%.3f", v.fraction);
        out << v.chrom << '\t' << position << '\t' << variantTypeName(v.type) << '\t' << orNone(v.ref) << '\t'
            << orNone(v.alt) << '\t' << length << '\t' << v.depth << '\t' << v.support << '\t' << fraction << '\t'
            << v.filter << '\t' << (v.contig.empty() ? "-" : v.contig) << '\t'
            << (v.contigPos >= 0 ? v.contigPos + 1 : 0) << '\n';
    }
    return out.str();
}

std::string formatVariantsVcf(const std::vector<Variant>& variants, const std::vector<Read>& reference,
                              const std::string& source) {
    std::ostringstream out;
    out << "##fileformat=VCFv4.2\n";
    out << "##source=" << source << '\n';
    for (const Read& r : reference) out << "##contig=<ID=" << r.name << ",length=" << r.seq.size() << ">\n";
    out << "##INFO=<ID=TYPE,Number=1,Type=String,Description=\"SNP, INS ose DEL\">\n";
    out << "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Reads qe mbulojne vendin\">\n";
    out << "##INFO=<ID=AS,Number=1,Type=Integer,Description=\"Reads qe mbeshtesin alelin ALT\">\n";
    out << "##INFO=<ID=AF,Number=1,Type=Float,Description=\"AS / DP\">\n";
    out << "##INFO=<ID=CONTIG,Number=1,Type=String,Description=\"Contig-u ku u gjet varianti\">\n";
    out << "##FILTER=<ID=LowDepth,Description=\"Mbulim me i vogel se minimumi\">\n";
    out << "##FILTER=<ID=LowSupport,Description=\"Pak reads e mbeshtesin alelin\">\n";
    out << "##FILTER=<ID=Mixed,Description=\"Vend i perzier: dy alele me mbeshtetje te konsiderueshme\">\n";
    out << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    char fraction[32];
    for (const Variant& v : variants) {
        const std::string& R = reference[static_cast<std::size_t>(v.refIndex)].seq;
        std::string refAllele = v.ref;
        std::string altAllele = v.alt;
        long position = v.pos + 1;   // 1-based
        if (v.type != VariantType::SNP) {
            // Indel-et në VCF kanë bazën ankorë para tyre (ose pas tyre në fillim të sekuencës).
            if (v.pos > 0) {
                const char anchor = R[static_cast<std::size_t>(v.pos - 1)];
                refAllele.insert(refAllele.begin(), anchor);
                altAllele.insert(altAllele.begin(), anchor);
                position = v.pos;
            } else {
                const std::size_t after = static_cast<std::size_t>(v.pos) + v.ref.size();
                const char anchor = after < R.size() ? R[after] : 'N';
                refAllele += anchor;
                altAllele += anchor;
                position = 1;
            }
        }
        std::snprintf(fraction, sizeof(fraction), "%.3f", v.fraction);
        out << v.chrom << '\t' << position << "\t.\t" << refAllele << '\t' << altAllele << "\t.\t" << v.filter
            << "\tTYPE=" << variantTypeName(v.type) << ";DP=" << v.depth << ";AS=" << v.support << ";AF=" << fraction;
        if (!v.contig.empty()) out << ";CONTIG=" << v.contig;
        out << '\n';
    }
    return out.str();
}

bool loadVariantsTsv(const std::string& path, std::vector<Variant>& out, std::string& error) {
    std::ifstream input(path);
    if (!input) {
        error = "Skedari i varianteve nuk u hap: " + path;
        return false;
    }
    std::string line;
    std::map<std::string, std::size_t> column;
    std::map<std::string, std::int32_t> chromIndex;
    while (std::getline(input, line)) {
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '#') {
            const std::vector<std::string> names = splitTabs(line.substr(1));
            column.clear();
            for (std::size_t i = 0; i < names.size(); ++i) column[names[i]] = i;
            continue;
        }
        if (column.empty()) {
            error = "Mungon header-i (#chrom pos type ref alt) te: " + path;
            return false;
        }
        const std::vector<std::string> fields = splitTabs(line);
        auto get = [&](const std::string& name) -> std::string {
            const auto found = column.find(name);
            if (found == column.end() || found->second >= fields.size()) return std::string();
            return fields[found->second];
        };
        Variant v;
        v.chrom = get("chrom");
        const std::string type = get("type");
        if (type == "SNP") v.type = VariantType::SNP;
        else if (type == "INS") v.type = VariantType::Insertion;
        else if (type == "DEL") v.type = VariantType::Deletion;
        else continue;
        v.ref = get("ref");
        v.alt = get("alt");
        if (v.ref == "-") v.ref.clear();
        if (v.alt == "-") v.alt.clear();
        long position = 0;
        try {
            position = std::stol(get("pos"));
        } catch (...) {
            continue;
        }
        v.pos = static_cast<std::int32_t>(v.type == VariantType::Insertion ? position : position - 1);
        const std::string filter = get("filter");
        v.filter = filter.empty() ? "PASS" : filter;
        const std::string depth = get("depth");
        if (!depth.empty()) v.depth = std::atoi(depth.c_str());
        const auto found = chromIndex.find(v.chrom);
        if (found == chromIndex.end()) {
            const std::int32_t index = static_cast<std::int32_t>(chromIndex.size());
            chromIndex[v.chrom] = index;
            v.refIndex = index;
        } else {
            v.refIndex = found->second;
        }
        out.push_back(v);
    }
    return true;
}
