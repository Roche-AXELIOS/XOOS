/**
 * This file (rdb-2bit-utils.h) contains utility functions to decode 2-bit
 * encoded DNA bases and quality scores.
 */

#pragma once

#include <array>

#include <xoos/types/int.h>

namespace xoos::demux {
// Phred scores: Q8, Q13, Q14, Q21.
constexpr std::array<char, 4> kQual{')', '.', '/', '6'};

void Reverse2BitOrder(u8* sequence, std::size_t sequence_length);
void DecodeDnaBases(const u8* encoded, char* buffer, std::size_t length);
void DecodeQualScores(const u8* encoded, char* buffer, std::size_t length);
}  // namespace xoos::demux
