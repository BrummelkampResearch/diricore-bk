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

	Transcript(const std::string &id, char strand,
		std::vector<StrandPosition> &&exons,
		const std::vector<StrandPosition> &cds)
		: m_id(id)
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
			m_cdsbegin = to_transcript_pos(cds.front().end - 1);
			m_cdsend = to_transcript_pos(cds.back().begin) + 1;
		}
	}

	std::string m_id;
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
			result = result and std::find_if(m_exons.begin(), m_exons.end(), [p=pp](const StrandPosition &s)
						{ return p.begin >= s.begin and p.end <= s.end; }) != m_exons.end();
		}

		return result;
	}

	uint32_t to_transcript_pos(uint32_t p) const
	{
		if (m_strand == '+')
		{
			for (uint32_t l = 0; auto &exon : m_exons)
			{
				if (p >= exon.begin and p < exon.end)
					return l + (p - exon.begin);

				if (p > exon.end)
					l += exon.end - exon.begin;
			}
		}
		else
		{
			for (uint32_t l = 0; auto &exon : m_exons)
			{
				if (p >= exon.begin and p < exon.end)
					return l + exon.end - p;

				if (p < exon.begin)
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

	std::vector<StrandPosition> exons, cds;
	std::vector<Chrom> result;
	std::string transcript_id;
	int start_codon_length = 0, stop_codon_length = 0, cds_length = 0;
	char strand = 0;

	std::string line;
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

		std::string next_transcript_id{ get_gtf_attribute(f[8], "transcript_id") };

		if (next_transcript_id != transcript_id)
		{
			try
			{
				if ((strand == '+' or strand == '-') and start_codon_length == 3 and stop_codon_length == 3 and (cds_length % 3) == 0)
					gene.transcripts.emplace_back(transcript_id, strand, std::move(exons), cds);
			}
			catch (const std::exception &ex)
			{
				// std::cerr << ex.what() << '\n';
			}

			transcript_id = next_transcript_id;
			cds.clear();
			exons.clear();
			start_codon_length = stop_codon_length = cds_length = 0;
			strand = f[6].front();
		}
		else if (strand != f[6].front())
			strand = 0; // flag inconsistent strand

		if (f[2] == "start_codon")
		{
			start_codon_length += end - begin;
			continue;
		}

		if (f[2] == "stop_codon")
		{
			stop_codon_length += end - begin;
			continue;
		}

		if (f[2] == "CDS")
		{
			cds.emplace_back(begin, end);
			cds_length += end - begin;
		}
		else
			exons.emplace_back(begin, end);
	}

	// store the last one too
	if (not result.empty() and not cds.empty())
	{
		try
		{
			if ((strand == '+' or strand == '-') and start_codon_length == 3 and stop_codon_length == 3 and (cds_length % 3) == 0)
				result.back().genes.back().transcripts.emplace_back(transcript_id, strand, std::move(exons), cds);
		}
		catch (const std::exception &ex)
		{
			// std::cerr << ex.what() << '\n';
		}
	}

	for (auto &chrom : result)
	{
		chrom.genes.erase(
			std::remove_if(chrom.genes.begin(), chrom.genes.end(), [](Gene &gene)
				{ return gene.transcripts.empty(); }),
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

	std::ifstream intest("/tmp/test-output.txt");
	std::string testline;
	std::getline(intest, testline);
	std::getline(intest, testline);

	std::set<std::string> unmapped_references;

	while (r.GetNextAlignmentCore(al))
	{
		al.BuildCharData();
		// std::cout << al.Name << "\n";

		if (al.MapQuality < min_aqual)
			continue;

		if (not al.IsPrimaryAlignment())
			continue;

		if (not al.IsMapped())
			continue;

		if (al.Length < (kMaxLookAtCodons + 1) * 3)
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

if (al.Name == "NDX550250:468:H35T5BGYW:4:22412:3972:11073")
	std::cout << ".\n";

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

		std::map<std::string, const Transcript *> tix;

		auto &chrom = transcripts[transcript_ix[al.RefID]];
		
		int count_genes = 0;
		for (auto &gene : chrom.genes)
		{
			// if (gene.id == "ENSG00000188976")
			for (bool first = true; auto &transcript : gene.transcripts)
			{
				if (transcript.position_in_CDS(al.IsReverseStrand() ? '-' : '+', al_pos))
				{
					if (std::exchange(first, false))
						++count_genes;

					tix.emplace(transcript.m_id, &transcript);
				}
			}
		}

		// Ambiguous location
		if (count_genes != 1)
			continue;

		for (auto &[id, transcript] : tix)
		{
			int64_t offset, pos;

			if (al.IsReverseStrand())
				pos = al_pos.back().end - 1;
			else
				pos = al_pos.front().begin;

			offset = transcript->to_transcript_pos(pos);
			offset -= transcript->m_cdsbegin;

			hits.emplace_back(transcript->m_id, offset, transcript->m_cdsend - transcript->m_cdsbegin);

			std::ostringstream os;

			os << transcript->m_id << "; p: " << pos << "; offset: " << offset << "; length: " << (transcript->m_cdsend - transcript->m_cdsbegin);

			auto l = os.str();
			if (l != testline)
				std::cout << "Fout: " << l << " != " << testline << "\n";
			else
			{
				std::cout << l << "\n";
				getline(intest, testline);
			}
		}

		if (hits.empty())
			continue;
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

			// for (auto &chr : transcripts)
			// {
			// 	for (auto &gene : chr.genes)
			// 	{
			// 		for (auto &transcript : gene.transcripts)
			// 		{
			// 			if (transcript.id == "ENST00000327044")
			// 				std::cout << transcript << '\n';
			// 		}
			// 	}
			// }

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
