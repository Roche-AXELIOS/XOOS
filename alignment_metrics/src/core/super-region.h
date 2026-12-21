#pragma once

#include <string>

#include <xoos/io/htslib-util/htslib-ptr.h>
#include <xoos/types/fs.h>
#include <xoos/types/int.h>
#include <xoos/types/vec.h>

#include "core/interval.h"

namespace xoos::alignment_metrics {

/**
 * A super region is a contiguous genomic interval that contains one or more subregions (regions of interest).
 * Super regions are used to group together nearby regions for more efficient processing of alignments.
 */
struct SuperRegion {
  std::string chromosome;
  // 0-based inclusive start position
  s64 start;
  // 0-based exclusive end position
  s64 end;
  vec<Interval> subregions;
  // True when the base before start is the same as the base at start.
  bool start_position_truncates_hp{false};
  // True when the base before end is the same as the base at end.
  bool end_position_truncates_hp{false};
};

// Creates a SuperRegion from a chromosome name and a vector of subregions.
SuperRegion CreateSuperRegion(const std::string& chromosome, const vec<Interval>& sub_regions);

// Creates an htslib region list from a SuperRegion for BAM file querying.
io::HtsRegListPtr CreateHtsRegList(const SuperRegion& super_region);

}  // namespace xoos::alignment_metrics
