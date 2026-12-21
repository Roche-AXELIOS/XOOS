#include "demux-and-trim-simplex-dual-paired.h"

#include <utility>

#include <xoos/types/vec.h>

namespace xoos::demux {

DemuxAndTrimSimplexDualPaired::DemuxAndTrimSimplexDualPaired(const DemuxAndTrimParam& param,
                                                             const vec<AdapterComponent>& components,
                                                             DualSidMatchingPolicy dual_sid_matching_policy)
    : DemuxAndTrimSimplex{param, components, std::move(dual_sid_matching_policy)} {
}

void DemuxAndTrimSimplexDualPaired::StoreBestCandidate(Candidates3p& candidates, const ScoredMatch& candidate) {
  const auto sid = candidate.match.BarcodeId();
  for (auto& existing : candidates) {
    if (existing.sid != sid) {
      continue;
    }
    if (candidate.score > existing.match.score) {
      existing.match = candidate;
    }
    return;
  }
  candidates.emplace_back(Candidate{.sid = sid, .match = candidate});
}

void DemuxAndTrimSimplexDualPaired::ConsiderPairsFor5pCandidate(const ScoredMatch& candidate_5p,
                                                                const Candidates3p& candidates_3p,
                                                                std::optional<PairedCandidate>& best_pair) const {
  for (const auto& candidate_3p : candidates_3p) {
    for (const auto& pairing : _dual_sid_matching_policy.PairingsFor3pSid(candidate_3p.sid)) {
      if (pairing.sid_5p_id != candidate_5p.match.BarcodeId() || candidate_5p.trim_pos >= candidate_3p.match.trim_pos) {
        continue;
      }

      const auto pair_score = candidate_5p.score + candidate_3p.match.score;
      if (best_pair.has_value() && pair_score <= best_pair->score) {
        continue;
      }

      best_pair = PairedCandidate{.sample_id = pairing.sample_id,
                                  .match_5p = candidate_5p,
                                  .match_3p = candidate_3p.match,
                                  .score = pair_score};
    }
  }
}

std::optional<DemuxAndTrimSimplex::ScoredMatch> DemuxAndTrimSimplexDualPaired::FindPaired3pCandidates(
    const FixedReadRecord& record,
    const SearchBounds& bounds,
    const s32 search_limit,
    Candidates3p& candidates_3p) const {
  std::optional<ScoredMatch> best;
  auto search_pos = bounds.length;
  vec<MatchInfo> matches;
  while (search_pos > search_limit) {
    _sid_rev_matcher->FindNextBarcode(
        ReadEnd::k3p, search_pos, record.TwoBitsSeq(), static_cast<size_t>(bounds.length), matches);
    if (matches.empty()) {
      break;
    }
    search_pos = static_cast<s32>(matches.front().EPos()) - 1;
    for (const auto& match : matches) {
      if (match.SPos() < static_cast<u32>(search_limit)) {
        continue;
      }
      const auto candidate_3p = Score3pMatch(record, match, bounds, std::nullopt, std::nullopt);
      if (!candidate_3p.has_value() || candidate_3p->score < bounds.min_score_3p) {
        continue;
      }
      if (!best.has_value() || candidate_3p->score > best->score) {
        best = candidate_3p;
      }

      StoreBestCandidate(candidates_3p, *candidate_3p);
    }
  }
  return best;
}

DemuxAndTrimSimplexDualPaired::Search5pResult DemuxAndTrimSimplexDualPaired::FindPaired5pCandidates(
    const FixedReadRecord& record,
    const SearchBounds& bounds,
    const s32 search_limit,
    const Candidates3p& candidates_3p) const {
  Search5pResult search_result;
  auto search_pos = 0;
  vec<MatchInfo> matches;
  while (search_pos < search_limit) {
    _sid_fwd_matcher->FindNextBarcode(
        ReadEnd::k5p, search_pos, record.TwoBitsSeq(), static_cast<size_t>(search_limit), matches);
    if (matches.empty()) {
      break;
    }
    search_pos = static_cast<s32>(matches.front().SPos()) + 1;
    for (const auto& match : matches) {
      const auto candidate_5p = Score5pMatch(record, match, bounds, std::nullopt, std::nullopt);
      if (!candidate_5p.has_value() || candidate_5p->score < bounds.min_score_5p) {
        continue;
      }

      if (!search_result.best.has_value() || candidate_5p->score > search_result.best->score) {
        search_result.best = candidate_5p;
      }
      ConsiderPairsFor5pCandidate(*candidate_5p, candidates_3p, search_result.best_pair);
    }
  }
  return search_result;
}

const TrimInfoSimplex& DemuxAndTrimSimplexDualPaired::operator()(FixedReadRecord& record) const {
  auto& result = record.trim_info_simplex;
  result.Clear();
  const auto bounds = MakeSearchBounds(static_cast<s32>(record.SeqLen()));
  result.insert.epos = static_cast<u32>(bounds.length);
  // The trimmer is shared by Taskflow workers, so mutable candidate storage must be thread-local.
  thread_local CandidateScratch scratch;
  scratch.candidates_3p.clear();

  const auto best_3p = FindPaired3pCandidates(record, bounds, bounds.min_insert_len, scratch.candidates_3p);
  const auto search_5p =
      FindPaired5pCandidates(record, bounds, bounds.length - bounds.min_insert_len, scratch.candidates_3p);
  // Check pair existence before dereferencing it or comparing its score with singleton candidates.
  if (search_5p.best_pair.has_value()) {
    const auto& pair = *search_5p.best_pair;
    // A pair replaces independent results only when its combined score beats both singleton scores.
    const bool pair_beats_5p_singleton = !search_5p.best || pair.score > search_5p.best->score;
    const bool pair_beats_3p_singleton = !best_3p || pair.score > best_3p->score;
    if (pair_beats_5p_singleton && pair_beats_3p_singleton) {
      result.sid = pair.sample_id;
      result.sid_5p = pair.sample_id;
      result.sid_5p_edist = pair.match_5p.match.EDist();
      result.score_5p = pair.match_5p.score;
      result.sid_3p = pair.sample_id;
      result.sid_3p_edist = pair.match_3p.match.EDist();
      result.score_3p = pair.match_3p.score;
      result.insert.spos = static_cast<u32>(pair.match_5p.trim_pos);
      result.insert.epos = static_cast<u32>(pair.match_3p.trim_pos);
      result.sid_pair_override_5p =
          search_5p.best && search_5p.best->match.BarcodeId() != pair.match_5p.match.BarcodeId();
      result.sid_pair_override_3p = best_3p && best_3p->match.BarcodeId() != pair.match_3p.match.BarcodeId();
      return result;
    }
  }

  result.Clear();
  ReconstructIndependentResult(bounds, search_5p.best, best_3p, result);
  CompletePartialStem(record, bounds, result);
  return result;
}

}  // namespace xoos::demux
