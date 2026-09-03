/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2024 NKI/AVL, Netherlands Cancer Institute
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this
 *    list of conditions and the following disclaimer
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
 * ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

#pragma once

#include <algorithm>
#include <compare>
#include <cstdint>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// --------------------------------------------------------------------

struct StrandPosition
{
	uint32_t begin, end;

	constexpr bool overlaps(const StrandPosition &p) const
	{
		return begin < p.end and end > p.begin;
	}

	constexpr auto operator<=>(const StrandPosition &p) const = default;

	friend std::ostream &operator<<(std::ostream &os, const StrandPosition &p)
	{
		os << '[' << p.begin << ',' << p.end << ')';
		return os;
	}
};

class TranscriptError : public std::invalid_argument
{
  public:
	TranscriptError()
		: std::invalid_argument("transcript error")
	{
	}
};

struct Transcript
{
	Transcript(Transcript &&) = default;
	Transcript &operator=(Transcript &&) = default;

	Transcript(const std::string &id, const std::string &gene_id, char strand,
		std::vector<StrandPosition> &&exons,
		const std::vector<StrandPosition> &cds)
		: m_id(id)
		, m_gene_id(gene_id)
		, m_strand(strand)
		, m_exons(std::forward<std::vector<StrandPosition>>(exons))
	{
		if (strand == '+')
		{
			m_cds = { cds.front().begin, cds.back().end };
			m_cdsbegin = to_transcript_pos(cds.front().begin);
			m_cdsend = to_transcript_pos(cds.back().end - 1) + 1;
		}
		else
		{
			m_cds = { cds.back().begin, cds.front().end };
			m_cdsbegin = to_transcript_pos(cds.back().end - 1);
			m_cdsend = to_transcript_pos(cds.front().begin) + 1;
		}
	}

	std::string m_id;
	std::string m_gene_id;
	char m_strand;
	std::vector<StrandPosition> m_exons;
	StrandPosition m_cds;
	uint32_t m_cdsbegin = 0, m_cdsend = 0;

	bool position_in_CDS(char strand, const std::vector<StrandPosition> &p) const
	{
		bool result = strand == m_strand;

		if (result)
		{
			if (strand == '+')
				result = p.front().begin >= m_exons.front().begin and p.back().end <= m_exons.back().end;
			else
				result = p.front().begin >= m_exons.back().begin and p.back().end <= m_exons.front().end;
		}

		for (auto &pp : p)
		{
			result = result and std::find_if(m_exons.begin(), m_exons.end(), [p = pp](const StrandPosition &s)
									{ return p.begin >= s.begin and p.end <= s.end; }) != m_exons.end();
		}

		return result;
	}

	// Transcript coordinates are measured from the 5' end of the transcript.
	// For a '+' strand gene the exons are stored in transcript (5' -> 3') order,
	// for a '-' strand gene they are stored in genomic order, i.e. reversed.
	uint32_t to_transcript_pos(uint32_t p) const
	{
		uint32_t l = 0;

		if (m_strand == '+')
		{
			for (auto &exon : m_exons)
			{
				if (p >= exon.begin and p < exon.end)
					return l + (p - exon.begin);

				l += exon.end - exon.begin;
			}
		}
		else
		{
			for (auto it = m_exons.rbegin(); it != m_exons.rend(); ++it)
			{
				auto &exon = *it;
				if (p >= exon.begin and p < exon.end)
					return l + (exon.end - 1 - p);

				l += exon.end - exon.begin;
			}
		}

		throw std::runtime_error("position not in interval");
	}

	friend std::ostream &operator<<(std::ostream &os, const Transcript &t)
	{
		os << t.m_id << '(' << std::string{ t.m_strand } << "): cds=" << t.m_cds << "; exons=";
		for (bool first = true; auto &exon : t.m_exons)
			os << (std::exchange(first, false) ? "" : ";") << exon;
		return os;
	}
};