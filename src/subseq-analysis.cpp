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

#include "config.hpp"
#include "revision.hpp"

#include "subseq-analysis.hpp"

#include <mcfp/mcfp.hpp>

#include <bamtools/api/BamReader.h>
#include <hdf5/serial/H5Cpp.h>

#include <zeep/unicode-support.hpp>

#include <numeric>
#include <mutex>
#include <set>
#include <thread>
#include <utility>

namespace fs = std::filesystem;

// --------------------------------------------------------------------

const int kLookAtCodons[] = { 3, 4, 5, 6 };
const int kMaxLookAtCodons = 6;
const int kRpfOverhangSize = 18;

// int VERBOSE = 0;

const char *kCodons[] = {
	"AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT", "AGA", "AGC", "AGG", "AGT", "ATA", "ATC", "ATG", "ATT",
	"CAA", "CAC", "CAG", "CAT", "CCA", "CCC", "CCG", "CCT", "CGA", "CGC", "CGG", "CGT", "CTA", "CTC", "CTG", "CTT",
	"GAA", "GAC", "GAG", "GAT", "GCA", "GCC", "GCG", "GCT", "GGA", "GGC", "GGG", "GGT", "GTA", "GTC", "GTG", "GTT",
	"TAA", "TAC", "TAG", "TAT", "TCA", "TCC", "TCG", "TCT", "TGA", "TGC", "TGG", "TGT", "TTA", "TTC", "TTG", "TTT"
};

const size_t kCodonCount = sizeof(kCodons) / sizeof(char *);

// --------------------------------------------------------------------

template <typename T>
struct CountMatrixT
{
  public:
	const size_t kDimY = 4, kDimZ = kCodonCount;

	CountMatrixT(size_t gene_count)
		: m_data(gene_count * kDimY * kDimZ)
	{
	}

	CountMatrixT(CountMatrixT &&) = default;

	void addone(size_t gene_ix, size_t lookat_ix, size_t codon_ix)
	{
		size_t ix = gene_ix * (kDimY * kDimZ) + lookat_ix * kDimZ + codon_ix;
		assert(ix < m_data.size());
		m_data[ix] += 1;
	}

	T get(size_t x, size_t y, size_t z) const
	{
		return m_data[x * kDimY * kDimZ + y * kDimZ + z];
	}

	void set(size_t x, size_t y, size_t z, T v) const
	{
		m_data[x * kDimY * kDimZ + y * kDimZ + z] = v;
	}

	T *data() { return m_data.data(); }
	const T *data() const { return m_data.data(); }

  private:
	std::vector<T> m_data;
};

using CountMatrix = CountMatrixT<int>;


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
			m_cdsbegin = to_transcript_pos(cds.front().end - 1);
			m_cdsend = to_transcript_pos(cds.back().begin) + 1;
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

struct Chrom
{
	std::string name;
	std::vector<Transcript> transcripts;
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
std::vector<Chrom> load_transcripts(const fs::path &file)
{
	std::ifstream in(file);
	if (not in.is_open())
		throw std::runtime_error("error opening transcripts file");

	std::vector<StrandPosition> exons, cds;
	std::vector<Chrom> result;
	std::string transcript_id, gene_id;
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

		std::string next_gene_id{ get_gtf_attribute(f[8], "gene_id") };
		std::string next_transcript_id{ get_gtf_attribute(f[8], "transcript_id") };

		if (next_transcript_id != transcript_id or next_gene_id != gene_id)
		{
			try
			{
				if ((strand == '+' or strand == '-') and start_codon_length == 3 and stop_codon_length == 3 and (cds_length % 3) == 0)
					chr.transcripts.emplace_back(transcript_id, gene_id, strand, std::move(exons), cds);
			}
			catch (const std::exception &ex)
			{
				// std::cerr << ex.what() << '\n';
			}

			transcript_id = next_transcript_id;
			gene_id = next_gene_id;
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
				result.back().transcripts.emplace_back(transcript_id, gene_id, strand, std::move(exons), cds);
		}
		catch (const std::exception &ex)
		{
			// std::cerr << ex.what() << '\n';
		}
	}

	return result;
}

// --------------------------------------------------------------------

std::string getAlignedSequence(const BamTools::BamAlignment &ba)
{
	std::string result = ba.QueryBases;

	if (ba.IsReverseStrand())
	{
		std::string rs;
		rs.reserve(result.length());

		for (auto si = result.rbegin(); si != result.rend(); ++si)
		{
			switch (std::toupper(*si))
			{
				case 'A': rs.push_back('T'); break;
				case 'T': rs.push_back('A'); break;
				case 'C': rs.push_back('G'); break;
				case 'G': rs.push_back('C'); break;
				default: rs.push_back('N');
			}
		}

		std::swap(result, rs);
	}

	return result;
}

// --------------------------------------------------------------------

CountMatrix count_subsequences(BamTools::BamReader &r, const std::vector<Chrom> &transcripts,
	const std::vector<std::string> &genes, std::optional<int> framefilter, float min_aqual,
	std::ostream &log)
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
	CountMatrix result(genes.size());

	int n = 0;
	while (r.GetNextAlignmentCore(al))
	{
		if ((n++ % 1000000) == 0 and n != 1)
			log << "processed " << (n - 1) << " alignments\n";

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

		std::map<std::string, const Transcript *> tix;

		auto &chrom = transcripts[transcript_ix[al.RefID]];

		std::set<std::string> gene_ids;
		for (auto &transcript : chrom.transcripts)
		{
			if (transcript.position_in_CDS(al.IsReverseStrand() ? '-' : '+', al_pos))
			{
				gene_ids.emplace(transcript.m_gene_id);
				tix.emplace(transcript.m_id, &transcript);
			}
		}

		// Ambiguous location
		if (gene_ids.size() != 1)
			continue;

		std::set<int64_t> frames;

		for (auto &[id, transcript] : tix)
		{
			int64_t offset, pos;

			if (al.IsReverseStrand())
				pos = al.GetEndPosition() - 1;
			else
				pos = al.Position;

			offset = transcript->to_transcript_pos(pos);
			offset -= transcript->m_cdsbegin;

			auto cdslen = transcript->m_cdsend - transcript->m_cdsbegin;

			if (offset + kRpfOverhangSize < 0)
				continue;

			if (offset + kRpfOverhangSize >= cdslen)
				continue;

			auto frame = offset % 3;

			frames.insert(frame);
		}

		if (frames.size() != 1)
			continue;

		auto frame = *frames.begin();

		if (framefilter.has_value() and frame != *framefilter)
			continue;

		// Finally build the char data
		al.BuildCharData();

		auto seq = getAlignedSequence(al);

		size_t gene_ix = std::lower_bound(genes.begin(), genes.end(), *gene_ids.begin()) - genes.begin();
		assert(gene_ix < genes.size());

		for (size_t lookat_ix = 0; lookat_ix < 4; ++lookat_ix)
		{
			auto l = kLookAtCodons[lookat_ix];
			if (l * 3 - frame + 3 >= seq.length())
				break;

			auto codon = seq.substr(l * 3 - frame, 3);

			auto codon_i = std::lower_bound(kCodons, kCodons + kCodonCount, codon);
			if (codon_i == kCodons + kCodonCount)
				continue;
			auto codon_ix = codon_i - kCodons;

			result.addone(gene_ix, lookat_ix, codon_ix);
		}
	}

	if (not unmapped_references.empty())
	{
		log << "Warning, unmapped reference sequences: ";
		for (bool first = true; auto &s : unmapped_references)
		{
			if (not std::exchange(first, false))
				log << ", ";
			log << s;
		}
		log << "\n";
	}

	return result;
}

// --------------------------------------------------------------------

#if 0
int main(int argc, char *const argv[])
{
	auto &config = mcfp::config::instance();

	config.init("subseq-analysis [options] output-hdf5 input-bamfiles...",
		mcfp::make_option("help,h", "Display help message"),
		mcfp::make_option("version", "Print version"),

		mcfp::make_option<std::string>("transcripts", "Transcripts file to use"),
		mcfp::make_option<int>("frame-filter,f", 0, "Frame filter"),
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

	if (config.operands().size() < 2)
	{
		std::cout << config << "\n\nMissing input and output file\n";
		exit(1);
	}

	VERBOSE = config.count("verbose");

	// --------------------------------------------------------------------

	try
	{
		std::error_code ec;
		config.parse_config_file("config", "subseq-analysis.conf", { fs::current_path().string(), CONFIG_PATH }, ec);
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

		if (VERBOSE > 0)
			log << "Loading transcripts\n";

		auto transcripts = load_transcripts(config.get("transcripts"));

		// create a genes list
		std::vector<std::string> genes;
		for (auto &chr : transcripts)
		{
			for (auto &t : chr.transcripts)
			{
				if (genes.empty() or genes.back() != t.m_gene_id)
				{
					genes.push_back(t.m_gene_id);
					std::push_heap(genes.begin(), genes.end());
				}
			}
		}
		std::sort_heap(genes.begin(), genes.end());
		genes.erase(std::unique(genes.begin(), genes.end()), genes.end());

		auto framefile = config.operands().front();

		if (fs::exists(framefile))
			fs::remove(framefile);

		H5::H5File file(framefile, H5F_ACC_RDWR | H5F_ACC_CREAT);

		hsize_t dims[3] = {
			genes.size(), 4, kCodonCount
		};

		hsize_t chunk_dims[3] = {
			39, 4, kCodonCount
		};

		H5::DataSpace space(3, dims);
		auto pList = std::make_unique<H5::DSetCreatPropList>();
		pList->setChunk(3, chunk_dims);
		pList->setDeflate(4);

		for (int i = 0; fs::path bamfile : config.operands())
		{
			if (i++ == 0) // skip first operand
				continue;

			if (VERBOSE)
				log << "Processing " << bamfile << "\n";

			BamTools::BamReader br;
			if (not br.Open(bamfile))
				throw std::runtime_error("Error opening bamfile " + bamfile.string());

			auto data = count_subsequences(br, transcripts, genes, framefilter, min_aqual);

			H5::DataSet dataset = file.createDataSet("/" + bamfile.filename().replace_extension().string(),
				H5::PredType::STD_I32LE, space, *pList);
			dataset.write(data.data(), H5::PredType::NATIVE_INT);
		}
	}
	catch (const std::exception &ex)
	{
		std::cerr << ex.what() << '\n';
		exit(1);
	}

	return 0;
}
#endif

// --------------------------------------------------------------------

void run_subsequence_analysis(const fs::path &project,
	const fs::path &transcripts_file, std::optional<int> frame_filter,
	float min_aqual, std::ostream &log)
{
	try
	{
        H5::Exception::dontPrint();

		log << "Loading transcripts\n";

		auto transcripts = load_transcripts(transcripts_file);

		// create a genes list
		std::vector<std::string> genes;
		for (auto &chr : transcripts)
		{
			for (auto &t : chr.transcripts)
			{
				if (genes.empty() or genes.back() != t.m_gene_id)
				{
					genes.push_back(t.m_gene_id);
					std::push_heap(genes.begin(), genes.end());
				}
			}
		}
		std::sort_heap(genes.begin(), genes.end());
		genes.erase(std::unique(genes.begin(), genes.end()), genes.end());

		auto framefile = project / "frames.h5";

		if (fs::exists(framefile))
			fs::remove(framefile);

		H5::H5File file(framefile, H5F_ACC_RDWR | H5F_ACC_CREAT);

		hsize_t dims[3] = {
			genes.size(), 4, kCodonCount
		};

		hsize_t chunk_dims[3] = {
			39, 4, kCodonCount
		};

		H5::DataSpace space(3, dims);
		auto pList = std::make_unique<H5::DSetCreatPropList>();
		pList->setChunk(3, chunk_dims);
		pList->setDeflate(4);

		for (auto bi = fs::recursive_directory_iterator(project / "STAR"); bi != fs::recursive_directory_iterator(); ++bi)
		{
			if (bi->path().filename().string() != "accepted_hits.hqmapped.bam")
				continue;

			auto bamfile = bi->path();
			
			log << "Processing " << bamfile << "\n";

			BamTools::BamReader br;
			if (not br.Open(bamfile.string()))
				throw std::runtime_error("Error opening bamfile " + bamfile.string());

			auto data = count_subsequences(br, transcripts, genes, frame_filter, min_aqual, log);

			auto datasetname = bamfile.parent_path().filename().string();

			H5::DataSet dataset = file.createDataSet("/" + datasetname,
				H5::PredType::STD_I32LE, space, *pList);
			dataset.write(data.data(), H5::PredType::NATIVE_INT);
			dataset.close();
		}
	}
	catch (const H5::Exception &ex)
	{
		log << "\nH5 exception: " << ex.getDetailMsg() << "\n";
	}
	catch (const std::exception &e)
	{
		log << "\nError in subsequence analysis: " << e.what() << '\n';
	}
}

// --------------------------------------------------------------------

SubSequenceShifts load_subsequence_shift_data(
	const std::filesystem::path &experiment, const std::string &experiment_dataset,
	const std::filesystem::path &control, const std::string &control_dataset,
	int min_reads, int lookahead)
{
	if (lookahead < 3 or lookahead > 6)
		throw std::invalid_argument("Lookahead not in range [3-6]");
	
	// as index
	lookahead -= 3;

	H5::H5File file1(experiment / "frames.h5", H5F_ACC_RDONLY);
	H5::DataSet dataset1 = file1.openDataSet("/" + experiment_dataset);

	H5::H5File file2(control / "frames.h5", H5F_ACC_RDONLY);
	H5::DataSet dataset2 = file2.openDataSet("/" + control_dataset);

	auto space1 = dataset1.getSpace();
	auto space2 = dataset2.getSpace();

	if (space1.getSimpleExtentNdims() != 3 or space2.getSimpleExtentNdims() != 3)
		throw std::runtime_error("Unexpected data dimensions");

	hsize_t dim1[3], dim2[3];

	space1.getSimpleExtentDims(dim1);
	space2.getSimpleExtentDims(dim2);

	if (dim1[0] != dim2[0] or dim1[1] != dim2[1] or dim1[2] != dim2[2])
		throw std::runtime_error("Inconsistent dimensions");

	auto N = dim1[0] * dim1[1] * dim1[2];

	CountMatrixT<float> data1(dim1[0]);
	dataset1.read(data1.data(), H5::PredType::NATIVE_FLOAT);

	CountMatrixT<float> data2(dim1[0]);
	dataset2.read(data2.data(), H5::PredType::NATIVE_FLOAT);

	std::vector<float> ds(dim1[2], 0), cs(dim1[2], 0);

	SubSequenceShifts result{};

	for (size_t g_ix = 0; g_ix < dim1[0]; ++g_ix)
	{
		size_t GC_1 = 0, GC_2 = 0;

		for (size_t codon_ix = 0; codon_ix < dim1[2]; ++codon_ix)
		{
			GC_1 += data1.get(g_ix, lookahead, codon_ix);
			GC_2 += data2.get(g_ix, lookahead, codon_ix);
		}

		if (GC_1 < min_reads or GC_2 < min_reads)
			continue;
		
		++result.gene_count;

		// Normalize data
		for (size_t codon_ix = 0; codon_ix < dim1[2]; ++codon_ix)
		{
			// data1.set(g_ix, lookahead, codon_ix, data1.get(g_ix, lookahead, codon_ix) / GC_1);
			// data2.set(g_ix, lookahead, codon_ix, data2.get(g_ix, lookahead, codon_ix) / GC_2);

			assert(codon_ix < ds.size());
			ds[codon_ix] += data1.get(g_ix, lookahead, codon_ix) / GC_1;
			cs[codon_ix] += data2.get(g_ix, lookahead, codon_ix) / GC_2;
		}
	}

	if (result.gene_count > 0)
	{
		for (auto &dv : ds)
			dv /= ds.size();
		
		for (auto &cv : cs)
			cv /= cs.size();
		
		result.shifts.resize(dim1[2]);

		for (size_t i = 0; i < dim1[2]; ++i)
			result.shifts[i] = cs[i] ? (ds[i] - cs[i]) / cs[i] : 0;
	}

	return result;
}

// SubSequenceShifts load_subsequence_shift_data(const std::filesystem::path &project,
// 	const std::string &dataset, const std::string &control, int min_reads, int lookahead)
// {
// 	if (lookahead < 3 or lookahead > 6)
// 		throw std::invalid_argument("Lookahead not in range [3-6]");
	
// 	// as index
// 	lookahead -= 3;

// 	H5::H5File file(project / "frames.h5", H5F_ACC_RDONLY);
// 	H5::DataSet dataset1 = file.openDataSet("/" + dataset);
// 	H5::DataSet dataset2 = file.openDataSet("/" + control);

// 	auto space1 = dataset1.getSpace();
// 	auto space2 = dataset2.getSpace();

// 	if (space1.getSimpleExtentNdims() != 3 or space2.getSimpleExtentNdims() != 3)
// 		throw std::runtime_error("Unexpected data dimensions");

// 	hsize_t dim1[3], dim2[3];

// 	space1.getSimpleExtentDims(dim1);
// 	space2.getSimpleExtentDims(dim2);

// 	if (dim1[0] != dim2[0] or dim1[1] != dim2[1] or dim1[2] != dim2[2])
// 		throw std::runtime_error("Inconsistent dimensions");

// 	auto N = dim1[0] * dim1[1] * dim1[2];

// 	CountMatrixT<float> data1(dim1[0]);
// 	dataset1.read(data1.data(), H5::PredType::NATIVE_FLOAT);

// 	CountMatrixT<float> data2(dim1[0]);
// 	dataset2.read(data2.data(), H5::PredType::NATIVE_FLOAT);

// 	std::vector<float> ds(dim1[2], 0), cs(dim1[2], 0);

// 	SubSequenceShifts result{};

// 	for (size_t g_ix = 0; g_ix < dim1[0]; ++g_ix)
// 	{
// 		size_t GC_1 = 0, GC_2 = 0;

// 		for (size_t codon_ix = 0; codon_ix < dim1[2]; ++codon_ix)
// 		{
// 			GC_1 += data1.get(g_ix, lookahead, codon_ix);
// 			GC_2 += data2.get(g_ix, lookahead, codon_ix);
// 		}

// 		if (GC_1 < min_reads or GC_2 < min_reads)
// 			continue;
		
// 		++result.gene_count;

// 		// Normalize data
// 		for (size_t codon_ix = 0; codon_ix < dim1[2]; ++codon_ix)
// 		{
// 			// data1.set(g_ix, lookahead, codon_ix, data1.get(g_ix, lookahead, codon_ix) / GC_1);
// 			// data2.set(g_ix, lookahead, codon_ix, data2.get(g_ix, lookahead, codon_ix) / GC_2);

// 			assert(codon_ix < ds.size());
// 			ds[codon_ix] += data1.get(g_ix, lookahead, codon_ix) / GC_1;
// 			cs[codon_ix] += data2.get(g_ix, lookahead, codon_ix) / GC_2;
// 		}
// 	}

// 	if (result.gene_count > 0)
// 	{
// 		for (auto &dv : ds)
// 			dv /= ds.size();
		
// 		for (auto &cv : cs)
// 			cv /= cs.size();
		
// 		result.shifts.resize(dim1[2]);

// 		for (size_t i = 0; i < dim1[2]; ++i)
// 			result.shifts[i] = cs[i] ? (ds[i] - cs[i]) / cs[i] : 0;
// 	}

// 	return result;
// }
