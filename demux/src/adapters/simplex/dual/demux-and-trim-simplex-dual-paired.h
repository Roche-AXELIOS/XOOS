#pragma once

#include <cstddef>
#include <optional>

#include "adapters/simplex/demux-and-trim-simplex.h"

namespace xoos::demux {

/// @brief Demultiplexes dual-index simplex reads using paired sample-sheet evidence.
///
/// Unlike normal paired simplex, the SID identities at the two ends are different. The sample
/// sheet defines the valid pairs, so this class retains the best valid 3' candidate for each
/// observed SID. Valid 5' candidates are streamed against those 3' candidates, retaining the best
/// singleton and legal pair. Each end must independently clear its search-space-adjusted threshold.
/// When no legal pair is accepted, the existing independent reconstruction preserves dual-sid-mode
/// partial-read behavior.
class DemuxAndTrimSimplexDualPaired final : public DemuxAndTrimSimplex {
 public:
  DemuxAndTrimSimplexDualPaired(const DemuxAndTrimParam& param,
                                const vec<AdapterComponent>& components,
                                DualSidMatchingPolicy dual_sid_matching_policy);

  const TrimInfoSimplex& operator()(FixedReadRecord& record) const override;

 private:
  /** @brief The best valid 3' observation retained for one SID. */
  struct Candidate {
    /** @brief SID identity used to deduplicate observations. */
    u32 sid;
    /** @brief Scored match retained for this SID. */
    ScoredMatch match;
  };

  /** @brief Candidate storage reused by one worker while processing a read. */
  using Candidates3p = vec<Candidate>;

  /** @brief Thread-local scratch storage for the 3' candidates retained for pairing. */
  struct CandidateScratch {
    Candidates3p candidates_3p;

    CandidateScratch() {
      constexpr std::size_t kInitialCandidateCapacity = 8;
      candidates_3p.reserve(kInitialCandidateCapacity);
    }
  };

  /** @brief A legal sample-sheet pair and its two independently scored observations. */
  struct PairedCandidate {
    /** @brief Sample assigned by the 5'/3' SID pairing policy. */
    u32 sample_id;
    /** @brief Valid 5' observation in the pair. */
    ScoredMatch match_5p;
    /** @brief Valid 3' observation in the pair. */
    ScoredMatch match_3p;
    /** @brief Sum of the two independent observation scores. */
    s32 score;
  };

  /** @brief Best singleton 5' observation and best legal pair found during the second stage. */
  struct Search5pResult {
    std::optional<ScoredMatch> best;
    std::optional<PairedCandidate> best_pair;
  };

  /**
   * @brief Keeps the highest-scoring valid 3' observation for each SID.
   *
   * Candidates below the per-end threshold are filtered before this helper is called.
   * Only one observation is retained per SID, so a lower-scoring observation at a different trim
   * position is intentionally not preserved for geometric pairing alternatives. This bounds the
   * scratch storage and pair-evaluation work; shifted observations of the same SID normally
   * represent redundant evidence, so exhaustive retention is not worth the usual cost.
   *
   * @param candidates Per-SID 3' candidates retained for pairing.
   * @param candidate Newly scored valid 3' observation.
   */
  static void StoreBestCandidate(Candidates3p& candidates, const ScoredMatch& candidate);

  /**
   * @brief Updates the best legal pair using one 5' observation.
   *
   * A pair is considered only when the sample-sheet policy links the two SID identities and the
   * resulting trim boundaries leave a nonempty insert. Pair ranking uses the sum of the two
   * independently thresholded scores.
   *
   * @param candidate_5p Valid 5' observation currently being evaluated.
   * @param candidates_3p Best retained 3' observation for each observed SID.
   * @param[in,out] best_pair Best legal pair found so far.
   */
  void ConsiderPairsFor5pCandidate(const ScoredMatch& candidate_5p,
                                   const Candidates3p& candidates_3p,
                                   std::optional<PairedCandidate>& best_pair) const;

  /**
   * @brief Searches the 3' region and retains one valid observation per SID.
   *
   * The returned singleton is used when no legal pair wins; retained candidates are consumed by
   * FindPaired5pCandidates during the second search stage.
   *
   * @param record Read being searched.
   * @param bounds Read geometry and independent score thresholds.
   * @param search_limit Exclusive lower coordinate for 3' SID discovery.
   * @param[out] candidates_3p Per-SID candidates retained for pairing.
   * @return The strongest valid singleton 3' observation, if any.
   */
  std::optional<ScoredMatch> FindPaired3pCandidates(const FixedReadRecord& record,
                                                    const SearchBounds& bounds,
                                                    s32 search_limit,
                                                    Candidates3p& candidates_3p) const;

  /**
   * @brief Searches the 5' region and compares each valid observation with retained 3' candidates.
   *
   * The strongest singleton is retained separately from the strongest legal pair so the caller can
   * apply the pair-versus-singleton decision rule.
   *
   * @param record Read being searched.
   * @param bounds Read geometry and independent score thresholds.
   * @param search_limit Exclusive upper coordinate for 5' SID discovery.
   * @param candidates_3p Per-SID candidates produced by FindPaired3pCandidates.
   * @return The strongest singleton 5' observation and strongest legal pair, if any.
   */
  Search5pResult FindPaired5pCandidates(const FixedReadRecord& record,
                                        const SearchBounds& bounds,
                                        s32 search_limit,
                                        const Candidates3p& candidates_3p) const;
};

}  // namespace xoos::demux
