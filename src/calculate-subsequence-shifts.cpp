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

#include <mcfp/mcfp.hpp>

#include <bamtools/api/BamReader.h>
#include <hdf5/serial/H5Cpp.h>

#include <zeep/unicode-support.hpp>

#include <numeric>
#include <set>
#include <utility>

// --------------------------------------------------------------------

const int kLookAtCodons[] = { 3, 4, 5, 6 };
const int kMaxLookAtCodons = 6;
const int kRpfOverhangSize = 18;

int VERBOSE = 0;

const char *kCodons[] = {
	"AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT", "AGA", "AGC", "AGG", "AGT", "ATA", "ATC", "ATG", "ATT",
	"CAA", "CAC", "CAG", "CAT", "CCA", "CCC", "CCG", "CCT", "CGA", "CGC", "CGG", "CGT", "CTA", "CTC", "CTG", "CTT",
	"GAA", "GAC", "GAG", "GAT", "GCA", "GCC", "GCG", "GCT", "GGA", "GGC", "GGG", "GGT", "GTA", "GTC", "GTG", "GTT",
	"TAA", "TAC", "TAG", "TAT", "TCA", "TCC", "TCG", "TCT", "TGA", "TGC", "TGG", "TGT", "TTA", "TTC", "TTG", "TTT"
};

const size_t kCodonCount = sizeof(kCodons) / sizeof(char *);

// --------------------------------------------------------------------

struct CountMatrix
{
  public:
	const size_t kDimY = 4, kDimZ = kCodonCount;

	CountMatrix(size_t gene_count)
		: m_data(gene_count * kDimY * kDimZ)
	{
	}

	CountMatrix(CountMatrix &&) = default;

	int get(size_t x, size_t y, size_t z) const
	{
		return m_data[x * kDimY * kDimZ + y * kDimZ + z];
	}

	int *data() { return m_data.data(); }

  private:
	std::vector<int> m_data;
};

// --------------------------------------------------------------------

int main(int argc, char *const argv[])
{
	auto &config = mcfp::config::instance();

	config.init("subseq-analysis [options] input-hdf5 cond-id ref-id",
		mcfp::make_option("help,h", "Display help message"),
		mcfp::make_option("version", "Print version"),

		mcfp::make_option<int>("min-reads,m", 100, "Minimum number of reads per gene"),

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

	if (config.operands().size() != 3)
	{
		std::cout << config << "\n\nMissing operands\n";
		exit(1);
	}

	VERBOSE = config.count("verbose");

	// --------------------------------------------------------------------

	try
	{
		float min_reads = config.get<int>("min-reads");

		auto framefile = config.operands().front();

		H5::H5File file(framefile, H5F_ACC_RDONLY);
		H5::DataSet dataset1 = file.openDataSet(config.operands()[1]);
		H5::DataSet dataset2 = file.openDataSet(config.operands()[2]);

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

		std::cout << "N: " << N << "\n";

		CountMatrix data1(dim1[0]);
		dataset1.read(data1.data(), H5::PredType::NATIVE_INT);

		CountMatrix data2(dim1[0]);
		dataset2.read(data2.data(), H5::PredType::NATIVE_INT);

		size_t gene_count = 0;

		for (size_t g_ix = 0; g_ix < dim1[0]; ++g_ix)
		{
			for (size_t lookat_ix = 0; lookat_ix < dim1[1]; ++lookat_ix)
			{
				size_t GC_1 = 0, GC_2 = 0;

				for (size_t codon_ix = 0; codon_ix < dim1[2]; ++codon_ix)
				{
					GC_1 += data1.get(g_ix, lookat_ix, codon_ix);
					GC_2 += data2.get(g_ix, lookat_ix, codon_ix);
				}

				if (GC_1 >= min_reads and GC_2 >= min_reads)
					gene_count += 1;
			}
		}

		std::cout << "Gene count with >= min_reads: " << gene_count << '\n';
	}
	catch (const std::exception &ex)
	{
		std::cerr << ex.what() << '\n';
		exit(1);
	}

	return 0;
}
