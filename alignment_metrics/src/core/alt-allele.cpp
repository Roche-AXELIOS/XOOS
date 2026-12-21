#include "core/alt-allele.h"

#include <utility>

#include <xoos/types/int.h>
#include <xoos/util/hash.h>

namespace xoos::alignment_metrics {

size_t AltAlleleHash::operator()(const AltAllele& allele) const noexcept {
  size_t h1 = std::hash<u8>()(std::to_underlying(allele.type));
  size_t h2 = std::hash<std::string>()(allele.sequence);
  return util::hash::HashCombine(h1, h2);
}

}  // namespace xoos::alignment_metrics
