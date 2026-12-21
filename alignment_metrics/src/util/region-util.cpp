#include "util/region-util.h"

#include <algorithm>
#include <array>
#include <iterator>
#include <limits>
#include <optional>
#include <string>
#include <utility>

#include <csv.hpp>

#include <xoos/error/error.h>
#include <xoos/io/fasta-reader.h>
#include <xoos/io/htslib-util/htslib-ptr.h>
#include <xoos/io/htslib-util/htslib-util.h>
#include <xoos/log/logging.h>
#include <xoos/types/fs.h>
#include <xoos/types/int.h>
#include <xoos/util/sequence-functions.h>

#include "core/interval.h"
#include "io/bed-reader.h"

namespace xoos::alignment_metrics {

RegionsByChromosome MergeOverlappingRegions(RegionsByChromosome regions) {
  RegionsByChromosome merged_regions;
  for (auto& [chromosome, intervals] : regions) {
    if (!intervals.empty()) {
      if (!std::ranges::is_sorted(intervals)) {
        std::ranges::sort(intervals);
      }
      merged_regions[chromosome].emplace_back(intervals.at(0));
      for (size_t i = 1; i < intervals.size(); ++i) {
        const auto& curr = intervals.at(i);
        auto& prev = merged_regions[chromosome].back();
        if (curr.start < prev.end) {
          prev.end = std::max(prev.end, curr.end);
        } else {
          merged_regions[chromosome].emplace_back(curr);
        }
      }
    }
  }
  return merged_regions;
}

namespace {

// Extend a partition end position rightward so it does not fall in the middle of a homopolymer run, returning the
// adjusted end. Reads reference bases from `fasta_reader` on `chromosome` starting at `end`.
s64 ExtendEndToHomopolymerBoundary(io::FastaReader& fasta_reader, const std::string& chromosome, const s64 end) {
  s32 buffer_length = 1;
  if (end + buffer_length > std::numeric_limits<s32>::max()) {
    throw error::Error("End position is greater than max int");
  }
  const s64 contig_length = fasta_reader.GetContigLength(chromosome);
  auto ref_seq = fasta_reader.GetSequence(chromosome, static_cast<s32>(end - 1), static_cast<s32>(end + buffer_length));
  if (ref_seq.length() >= 2) {
    const char last_base = ref_seq[0];
    while (last_base == ref_seq[ref_seq.length() - 1] && last_base != 'N') {
      // FASTA fetches clamp past-end coordinates, so stop at the contig end explicitly.
      if (end + buffer_length >= contig_length) {
        return contig_length;
      }
      if (end + buffer_length + 1 > std::numeric_limits<s32>::max()) {
        throw error::Error("End position is greater than max int");
      }
      const std::string extension = fasta_reader.GetSequence(
          chromosome, static_cast<s32>(end + buffer_length), static_cast<s32>(end + buffer_length + 1));
      if (extension.empty()) {
        break;
      }
      ++buffer_length;
      ref_seq += extension;
    }
  }
  return end + buffer_length - 1;
}

bool IsPreviousBaseSameAsCurrent(io::FastaReader& fasta_reader, const std::string& chromosome, const s64 current_pos) {
  if (current_pos <= 0 || current_pos >= fasta_reader.GetContigLength(chromosome)) {
    return false;
  }
  const std::string bases = fasta_reader.GetSequence(chromosome, current_pos - 1, current_pos + 1, true);
  return bases.size() > 1 && bases[0] == bases[1] && sequence::IsACGT(bases[0]);
}

// Partition a single interval into region_size-sized regions, appending them to `out`. When `hp_aware` and a
// reader is available, non-final region ends are extended to the end of any homopolymer they land in.
void PartitionInterval(const Interval& interval,
                       const std::string& chromosome,
                       const u32 region_size,
                       const bool hp_aware,
                       std::optional<io::FastaReader>& fasta_reader,
                       vec<Interval>& out) {
  // Determine the full length of the target region and the number of regions it will be partitioned into.
  // Interval is 0-based half-open [start, end), so length = end - start.
  const s64 target_len = interval.end - interval.start;
  const s64 target_region_count = (target_len + region_size - 1) / region_size;

  // Generate a region for each partitioned region, the last region may be smaller than region_size
  // if the target region is not evenly divisible by region_size
  s64 beg = interval.start;
  s64 end = interval.start + region_size;
  for (auto j = 0; j < target_region_count; ++j) {
    // We have reached the end of the region
    if (beg >= interval.end) {
      break;
    }
    // Check if the end position is in the middle of a homopolymer
    if (j < target_region_count - 1 && hp_aware && fasta_reader.has_value()) {
      // If not the last region, then extend the end position to the end of the homopolymer
      end = ExtendEndToHomopolymerBoundary(fasta_reader.value(), chromosome, end);
    }
    end = std::min(end, interval.end);
    // Every partitioned chunk inherits the label bit vector of the interval it was cut from.
    out.emplace_back(beg, end, interval.labels);

    beg = end;
    end = std::min(beg + region_size, interval.end);
  }
}

}  // namespace

RegionsByChromosome PartitionRegions(const RegionsByChromosome& regions,
                                     const u32 region_size,
                                     const std::optional<fs::path>& reference_path,
                                     const bool hp_aware) {
  RegionsByChromosome partitioned_regions;
  std::optional<io::FastaReader> fasta_reader;
  if (reference_path.has_value() && fs::exists(reference_path.value())) {
    fasta_reader.emplace(reference_path.value());
  }
  for (const auto& [chromosome, intervals] : regions) {
    for (const auto interval : intervals) {
      PartitionInterval(interval, chromosome, region_size, hp_aware, fasta_reader, partitioned_regions[chromosome]);
    }
  }
  return partitioned_regions;
}

vec<SuperRegion> GroupRegions(RegionsByChromosome regions,
                              const u32 region_size,
                              const std::optional<fs::path>& reference_path,
                              const bool hp_aware,
                              const bool preserve_subregions_when_extending) {
  std::optional<io::FastaReader> fasta_reader;
  if (hp_aware && reference_path.has_value() && fs::exists(reference_path.value())) {
    fasta_reader.emplace(reference_path.value());
  }

  vec<SuperRegion> super_regions;
  for (auto& [chromosome, intervals] : regions) {
    size_t index = 0;
    while (index < intervals.size()) {
      const s64 group_start = intervals.at(index).start;
      const auto group_begin = intervals.begin() + ToSigned(index);
      const auto group_end = std::ranges::find_if(group_begin, intervals.end(), [&](const Interval& interval) {
        return !std::cmp_less(interval.start - group_start, region_size);
      });
      vec<Interval> subregions(group_begin, group_end);
      index = ToUnsigned(std::ranges::distance(intervals.begin(), group_end));

      auto& newly_added_super_region = super_regions.emplace_back(CreateSuperRegion(chromosome, subregions));

      // If we don't have a reference, skip HP-aware boundary extension and checking
      if (!fasta_reader.has_value()) {
        continue;
      }

      // Check if we need to absorb abutting intervals into the super region so that super region boundaries do not
      // split homopolymers
      bool stop_extending = false;
      while (index < intervals.size() && newly_added_super_region.subregions.back().end == intervals.at(index).start &&
             !stop_extending) {
        const s64 homopolymer_end =
            ExtendEndToHomopolymerBoundary(fasta_reader.value(), chromosome, intervals.at(index).start);
        if (homopolymer_end <= intervals.at(index).start) {
          break;
        }
        auto& interval = intervals.at(index);
        // Absorb the current abutting interval into the super region
        const s64 split_end =
            preserve_subregions_when_extending ? interval.end : std::min(homopolymer_end, interval.end);
        newly_added_super_region.subregions.emplace_back(interval.start, split_end, interval.labels);
        newly_added_super_region.end = split_end;
        // If we have absorbed only part of the current interval, update its start position
        // so the remaining part of the interval can be processed in the next iteration.
        // In this case, when split_end < interval.end, the end position of the absorbed part
        // is guaranteed to be at homopolymer_end because of the way split_end is calculated,
        // so no further extension is needed.
        if (split_end < interval.end) {
          interval.start = split_end;
          stop_extending = true;
        } else {
          // Otherwise, we have fully absorbed the current interval. We could end here either
          // because homopolymer_end is precisely at interval.end, or because we explicitly
          // specified to only absorb entire intervals. Since we can't reliably distinguish
          // between these two cases, we just move on to the next interval and check again
          // if further extension is needed.
          ++index;
        }
      }

      // Check if the base before the start position is the same as the base at the start position
      newly_added_super_region.start_position_truncates_hp =
          IsPreviousBaseSameAsCurrent(fasta_reader.value(), chromosome, newly_added_super_region.start);
      // Check if the base after the end position is the same as the base at the end position
      newly_added_super_region.end_position_truncates_hp =
          IsPreviousBaseSameAsCurrent(fasta_reader.value(), chromosome, newly_added_super_region.end);
    }
  }
  return super_regions;
}

}  // namespace xoos::alignment_metrics
