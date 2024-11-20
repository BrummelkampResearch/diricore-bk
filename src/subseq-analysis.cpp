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

/* code */

#include "config.hpp"
#include "revision.hpp"

#include <mcfp.hpp>

#include <bamtools/api/BamReader.h>
#include <hdf5/serial/H5Cpp.h>

#include <zeep/unicode-support.hpp>

#include <numeric>
#include <set>
#include <utility>

// --------------------------------------------------------------------

const std::size_t kLookAtCodons[] = { 3, 4, 5, 6 };
const std::size_t kMaxLookAtCodons = 6;

// --------------------------------------------------------------------

struct StrandPosition
{
	uint32_t begin, end;

	constexpr bool overlaps(const StrandPosition &p) const
	{
		return begin < p.end and end > p.begin;
	}

	constexpr auto operator<=>(const StrandPosition &p) const = default;
};

struct Transcript
{
	std::string id;
	char strand;
	std::vector<StrandPosition> exons;
	std::vector<StrandPosition> cds;
	uint32_t cdsbegin = 0, cdsend = 0, start_codon_length = 0, stop_codon_length = 0;

	uint32_t to_transcript_pos(uint32_t p) const
	{
		if (strand == '+')
		{
			for (uint32_t l = 0; auto &exon : exons)
			{
				if (p < exon.begin or p >= exon.end)
				{
					l += exon.end - exon.begin;
					continue;
				}

				return l + (p - exon.begin);
			}
		}
		else
		{
			for (uint32_t l = 0; auto &exon : exons)
			{
				if (p < exon.begin or p >= exon.end)
				{
					l += exon.end - exon.begin;
					continue;
				}

				return l + (p - exon.begin);
			}
		}

		throw std::runtime_error("position not in interval");
	}

	bool validate()
	{
		bool result = start_codon_length == 3 and stop_codon_length == 3
			and not (cds.empty() or exons.empty());

		if (result)
		{
			if (strand == '+')
			{
				cdsbegin = to_transcript_pos(cds.front().begin);
				cdsend = to_transcript_pos(cds.back().end - 1) + 1;
			}
			else
			{
				cdsbegin = to_transcript_pos(cds.front().end - 1);
				cdsend = to_transcript_pos(cds.back().begin) + 1;
			}

			if ((cdsend - cdsbegin) % 3 != 0)
				result = false;
		}

		return result;
	}
};

struct Gene
{
	std::string id;
	std::vector<Transcript> transcripts;
};

struct Chrom
{
	std::string name;
	std::vector<Gene> genes;
};

std::string_view get_gtf_attribute(std::string_view s, std::string_view name)
{
	enum State
	{
		START,
		NAME,
		SEPARATOR,
		VALUE,
		END
	} state = START;

	std::string_view attr_name, attr_value;
	std::string_view::iterator si_s;

	auto si = s.begin();
	while (si != s.end())
	{
		auto ch = *si++;
		switch (state)
		{
			case START:
				if (ch == ' ')
					continue;
				if (not std::isalnum(ch))
					throw std::runtime_error("Invalid name in GTF Attributes");
				si_s = si - 1;
				attr_name = { si_s, si };
				state = NAME;
				break;

			case NAME:
				if (ch == ' ')
					state = SEPARATOR;
				else if (std::isalnum(ch) or ch == '_')
					attr_name = { si_s, si };
				else
					throw std::runtime_error("Invalid name in GTF Attributes");
				break;

			case SEPARATOR:
				if (ch == ' ')
					continue;
				else if (ch == '"')
				{
					state = VALUE;
					si_s = si;
					attr_value = { si_s, si };
				}
				else
					throw std::runtime_error("Invalid value in GTF Attributes");
				break;

			case VALUE:
				if (ch == '"')
					state = END;
				else
					attr_value = { si_s, si };
				break;

			case END:
				if (ch == ';' and attr_name == name)
					return attr_value;
				attr_value = { s.end(), s.end() };
				state = START;
				break;
		}
	}

	return { s.end(), s.end() };
}

// assuming Ensembl file as ordered by gene -> transcript -> exon
std::vector<Chrom> load_transcripts(const std::filesystem::path &file)
{
	std::ifstream in(file);
	if (not in.is_open())
		throw std::runtime_error("error opening transcripts file");

	std::vector<std::string> exons, cds;

	std::string line;

	std::vector<Chrom> result;

	while (getline(in, line))
	{
		if (line.starts_with("#"))
			continue;

		std::vector<std::string> f;
		zeep::split(f, line, "\t");

		if (f.size() != 9 or (f[2] != "exon" and f[2] != "CDS" and f[2] != "start_codon" and f[2] != "stop_codon"))
			continue;

		uint32_t begin = 0, end = 0;
		if (auto r = std::from_chars(f[3].data(), f[3].data() + f[3].length(), begin); r.ec != std::errc{} or begin == 0)
			continue;
		begin -= 1;

		char strand = f[6].front();

		if (auto r = std::from_chars(f[4].data(), f[4].data() + f[4].length(), end); r.ec != std::errc{} or end < begin)
			continue;

		// new chrom?
		if (result.empty() or f[0] != result.back().name)
			result.push_back({ f[0] });

		auto &chr = result.back();
		auto &genes = chr.genes;

		std::string gene_id{ get_gtf_attribute(f[8], "gene_id") };

		// new gene?
		if (genes.empty() or gene_id != genes.back().id)
			genes.push_back({ gene_id });

		auto &gene = genes.back();
		auto &transcripts = gene.transcripts;

		std::string transcript_id{ get_gtf_attribute(f[8], "transcript_id") };

		if (transcripts.empty() or transcripts.back().id != transcript_id)
			transcripts.push_back({ transcript_id, strand });
		else if (transcripts.back().strand != strand)
			throw std::runtime_error("Inconsistent strands in transcript " + transcript_id);

		auto &transcript = transcripts.back();

		if (f[2] == "start_codon")
		{
			transcript.start_codon_length += end - begin;
			continue;
		}

		if (f[2] == "stop_codon")
		{
			transcript.stop_codon_length += end - begin;
			continue;
		}

		if (f[2] == "CDS")
			transcript.cds.emplace_back(begin, end);
		else
			transcript.exons.emplace_back(begin, end);
	}

	for (auto &chrom : result)
	{
		for (auto &gene : chrom.genes)
		{
			gene.transcripts.erase(
				std::remove_if(gene.transcripts.begin(), gene.transcripts.end(), [](Transcript &t)
					{ return not t.validate(); }),
				gene.transcripts.end());
		}

		chrom.genes.erase(
			std::remove_if(chrom.genes.begin(), chrom.genes.end(), [](Gene &gene) { return gene.transcripts.empty(); }),
			chrom.genes.end());
	}

	return result;
}

// --------------------------------------------------------------------

void count_subsequences(BamTools::BamReader &r, const std::vector<Chrom> &transcripts,
	std::optional<int> framefilter, float min_aqual)
{
	BamTools::BamAlignment al;
	std::vector<std::string> reference_sequences;
	std::transform(r.GetReferenceData().begin(), r.GetReferenceData().end(),
		std::back_inserter(reference_sequences), [](const BamTools::RefData &d)
		{ return d.RefName; });

	std::vector<int> transcript_ix(reference_sequences.size(), -1);
	for (int ri = 0; auto &s : reference_sequences)
	{
		int ci = -1;
		if (auto i = std::find_if(transcripts.begin(), transcripts.end(), [s](const Chrom &chr)
				{ return chr.name == s; });
			i != transcripts.end())
			ci = i - transcripts.begin();

		transcript_ix[ri++] = ci;
	}

	std::set<std::string> unmapped_references;

	while (r.GetNextAlignmentCore(al))
	{
		al.BuildCharData();
		std::cout << al.Name << "\n";

		if (al.MapQuality < min_aqual)
			continue;

		if (not al.IsPrimaryAlignment())
			continue;

		if (not al.IsMapped())
			continue;

		if (al.Length < kMaxLookAtCodons * 3)
			continue;

		if (std::find_if(al.CigarData.begin(), al.CigarData.end(), [](BamTools::CigarOp op)
				{ return op.Type == 'D' or op.Type == 'I'; }) != al.CigarData.end())
			continue;

		if (al.RefID >= reference_sequences.size())
			continue;

		// std::cout << reference_sequences[al.RefID] << "\n";
		if (transcript_ix[al.RefID] < 0)
		{
			unmapped_references.insert(reference_sequences[al.RefID]);
			continue;
		}

		std::vector<StrandPosition> al_pos;
		for (uint32_t offset = al.Position; auto &c : al.CigarData)
		{
			if (c.Type == 'M')
				al_pos.emplace_back(offset, offset + c.Length);
			if (c.Type != 'I' and c.Type != 'S' and c.Type != 'H' and c.Type != 'P')
			offset += c.Length;
		}

		// for (auto &p : al_pos)
		// 	std::cout << p.begin << "; " << p.end << "\n";

		std::vector<std::tuple<std::string, uint32_t, uint32_t>> hits;

		auto &chrom = transcripts[transcript_ix[al.RefID]];
		for (auto &gene : chrom.genes)
		{
if (gene.id == "ENSG00000188976")
	std::cout << "hit\n";
			for (auto &transcript : gene.transcripts)
			{
				// if (transcript.exons.back().end < al.Position)
				// 	break;
				// if (transcript.exons.front().begin > al.Position)
				// 	continue;

				for (bool found = false; auto &te : transcript.cds)
				{
					for (auto &a_p : al_pos)
					{
						if (a_p.overlaps(te))
						{
							uint32_t offset;
							if (al.IsReverseStrand())
								offset = transcript.to_transcript_pos(a_p.end - 1) - transcript.cdsbegin;
							else
								offset = transcript.to_transcript_pos(a_p.begin) - transcript.cdsbegin;

							hits.emplace_back(transcript.id, offset, transcript.cdsend - transcript.cdsbegin);
							found = true;
							break;
						}
					}

					if (found)
						break;
				}
			}
		}

		if (hits.empty())
			continue;

		// al.BuildCharData();
		// std::cout << al.Name << "\n";

		for (auto &[tid, p, l] : hits)
			std::cout << tid << "; offset: " << p << "; length: " << l << "\n";
	}

	if (not unmapped_references.empty())
	{
		std::cerr << "Warning, unmapped reference sequences: ";
		for (bool first = true; auto &s : unmapped_references)
		{
			if (not std::exchange(first, false))
				std::cerr << ", ";
			std::cerr << s;
		}
		std::cerr << "\n";
	}
}

// --------------------------------------------------------------------

int main(int argc, char *const argv[])
{
	auto &config = mcfp::config::instance();

	config.init("subseq-analysis [options] output-hdf5 input-bamfiles...",
		mcfp::make_option("help,h", "Display help message"),
		mcfp::make_option("version", "Print version"),

		mcfp::make_option<std::string>("transcripts", "Transcripts file to use"),
		mcfp::make_option<int>("frame-filter,f", "Frame filter"),
		mcfp::make_option<float>("min-qual,a", 0.f, "Minimal read quality"),

		mcfp::make_option("verbose,v", "verbose output"));

	config.parse(argc, argv);

	// --------------------------------------------------------------------

	if (config.has("version"))
	{
		write_version_string(std::cout, config.has("verbose"));
		exit(0);
	}

	if (config.has("help"))
	{
		std::cout << config << "\n"
				  << "\n"
				  << R"(This is a reimplementation of a python script that was part of diricore.)" << "\n"
				  << "\n";
		exit(0);
	}

	if (config.operands().size() != 2)
	{
		std::cout << config << "\n\nMissing input and output file\n";
		exit(1);
	}

	// --------------------------------------------------------------------

	try
	{
		std::error_code ec;
		config.parse_config_file("config", "subseq-analysis.conf", { std::filesystem::current_path().string(), CONFIG_PATH }, ec);
		if (ec and ec != mcfp::config_error::config_file_not_found)
			throw std::system_error(ec, "Error parsing config file");

		if (not config.has("transcripts"))
			throw std::runtime_error("Missing transcripts file option");

		std::optional<int> framefilter;
		if (config.has("frame-filter"))
		{
			framefilter = config.get<int>("frame-filter");
			if (*framefilter < 0 or *framefilter >= 3)
				throw std::runtime_error("Invalid frame");
		}

		float min_aqual = config.get<float>("min-qual");

		auto transcripts = load_transcripts(config.get("transcripts"));

		auto framefile = config.operands().front();

		H5::H5File file(framefile, H5F_ACC_RDWR | H5F_ACC_CREAT);

		for (int i = 0; auto &bamfile : config.operands())
		{
			if (i++ == 0) // skip first
				continue;

			BamTools::BamReader br;
			if (not br.Open(bamfile))
				throw std::runtime_error("Error opening bamfile " + bamfile);

			count_subsequences(br, transcripts, framefilter, min_aqual);

			break;
		}
	}
	catch (const std::exception &ex)
	{
		std::cerr << ex.what() << '\n';
		exit(1);
	}

	return 0;
}
