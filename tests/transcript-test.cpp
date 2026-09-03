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

#include "transcript.hpp"

#include <iostream>
#include <string>

// --------------------------------------------------------------------

int failures = 0;

#define check(cond) \
	do \
	{ \
		if (not(cond)) \
		{ \
			std::cerr << "FAILED: " << #cond << " at line " << __LINE__ << '\n'; \
			++failures; \
		} \
	} while (false)

// --------------------------------------------------------------------

int main()
{
	// '+' strand, single exon, CDS is the whole exon
	{
		Transcript t("t1", "g1", '+', { { 100, 500 } }, { { 100, 500 } });

		check(t.to_transcript_pos(100) == 0);
		check(t.to_transcript_pos(200) == 100);
		check(t.to_transcript_pos(499) == 399);

		check(t.m_cdsbegin == 0);
		check(t.m_cdsend == 400);
	}

	// '-' strand, single exon, CDS is the whole exon
	{
		Transcript t("t2", "g2", '-', { { 100, 500 } }, { { 100, 500 } });

		// the 5' end of the transcript is at the highest genomic coordinate
		check(t.to_transcript_pos(499) == 0);
		check(t.to_transcript_pos(200) == 299);
		check(t.to_transcript_pos(100) == 399);

		check(t.m_cdsbegin == 0);
		check(t.m_cdsend == 400);
	}

	// '+' strand, multiple exons
	// exons: [0,100) [200,300) [400,500), CDS: [20,100) [200,300) [400,480)
	// transcript coordinates: [0,100)=0..99, [200,300)=100..199, [400,500)=200..299
	{
		Transcript t("t3", "g3", '+',
			{ { 0, 100 }, { 200, 300 }, { 400, 500 } },
			{ { 20, 100 }, { 200, 300 }, { 400, 480 } });

		check(t.to_transcript_pos(0) == 0);
		check(t.to_transcript_pos(99) == 99);
		check(t.to_transcript_pos(200) == 100);
		check(t.to_transcript_pos(299) == 199);
		check(t.to_transcript_pos(400) == 200);
		check(t.to_transcript_pos(450) == 250);
		check(t.to_transcript_pos(499) == 299);

		check(t.m_cdsbegin == 20);
		check(t.m_cdsend == 280);
		check(t.m_cdsend - t.m_cdsbegin == 260);
	}

	// '-' strand, multiple exons (the reverse-strand bug)
	// exons: [0,100) [200,300) [400,500), CDS: [20,100) [200,300) [400,480)
	// the transcript runs 5' -> 3' from exon [400,500) down to [0,100)
	// transcript coordinates: [400,500)=0..99, [200,300)=100..199, [0,100)=200..299
	{
		Transcript t("t4", "g4", '-',
			{ { 0, 100 }, { 200, 300 }, { 400, 500 } },
			{ { 20, 100 }, { 200, 300 }, { 400, 480 } });

		check(t.to_transcript_pos(499) == 0);
		check(t.to_transcript_pos(450) == 49);
		check(t.to_transcript_pos(400) == 99);
		check(t.to_transcript_pos(299) == 100);
		check(t.to_transcript_pos(250) == 149);
		check(t.to_transcript_pos(200) == 199);
		check(t.to_transcript_pos(99) == 200);
		check(t.to_transcript_pos(50) == 249);
		check(t.to_transcript_pos(0) == 299);

		// CDS starts at the highest-genomic CDS exon (the 5' end, AUG)
		check(t.m_cdsbegin == 20);
		check(t.m_cdsend == 280);
		check(t.m_cdsend - t.m_cdsbegin == 260);
	}

	// a position inside an intron must throw
	{
		Transcript t("t5", "g5", '-', { { 0, 100 }, { 200, 300 } }, { { 0, 100 } });

		bool threw = false;
		try
		{
			(void)t.to_transcript_pos(150);
		}
		catch (const std::exception &)
		{
			threw = true;
		}

		check(threw);
	}

	if (failures == 0)
		std::cout << "All transcript tests passed\n";

	return failures == 0 ? 0 : 1;
}