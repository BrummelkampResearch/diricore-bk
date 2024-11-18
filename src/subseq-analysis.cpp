#include <mcfp.hpp>

#include <bamtools/api/BamReader.h>
#include <hdf5/serial/H5Cpp.h>

#include "revision.hpp"

int main(int argc, char * const argv[])
{
	auto &config = mcfp::config::instance();

	config.init("subseq-analysis [options] input-bamfile output-hdf5",
		mcfp::make_option("help,h", "Display help message"),
		mcfp::make_option("version", "Print version"),

		mcfp::make_option("verbose,v", "verbose output")
	);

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
	
	auto hdfile = config.operands().back();

	H5::H5File file(hdfile, H5F_ACC_RDWR | H5F_ACC_CREAT);



	
	return 0;
}
