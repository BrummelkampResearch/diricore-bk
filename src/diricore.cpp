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

#include "mrsrc.hpp"
#include "subseq-analysis.hpp"
#include "tee.hpp"

#include <date/date.h>
#include <gxrio.hpp>
#include <mcfp/mcfp.hpp>
#include <nlohmann/json.hpp>

#include <chrono>
#include <fstream>
#include <iostream>
#include <mutex>
#include <regex>
#include <thread>

#include <wait.h>

using json = nlohmann::json;
namespace fs = std::filesystem;

// --------------------------------------------------------------------

int VERBOSE = 0;

// --------------------------------------------------------------------

class diricore_project
{
  public:
	diricore_project(const std::filesystem::path &dir);

	void create(const fs::path &input_dir, const std::vector<fs::path> &fastq_files);

	json collect_stats() const;

  private:
	void run_process(const std::string &script, std::vector<char const *> argv,
		std::ostream &log);

	std::filesystem::path m_dir;
	json m_manifest;
};

diricore_project::diricore_project(const std::filesystem::path &dir)
	: m_dir(dir)
{
}

void diricore_project::create(const fs::path &input_dir, const std::vector<fs::path> &fastq_files)
{
	auto &config = mcfp::config::instance();

	auto data_dir = config.get("data-dir");
	auto species = config.get("species");
	auto adapter = config.get("adapter");
	auto reference = config.get("reference-" + species);
	auto transcript = config.get("transcripts-" + species);
	auto frame_filter = config.get<int>("frame-filter");
	float min_aqual = config.get<float>("min-qual");

	m_manifest = {
		{ "data_dir", data_dir },
		{ "species", species },
		{ "adapter", adapter },
		{ "reference", reference },
		{ "transcript", transcript },
		{ "frame_filter", frame_filter },
		{ "min_aqual", min_aqual }
	};

	using namespace date;
	using namespace std::chrono;

	std::ostringstream os;
	os << floor<seconds>(std::chrono::system_clock::now());
	m_manifest["created"] = os.str();

	std::error_code ec;

	fs::create_directories(m_dir, ec);

	if (ec)
		throw std::system_error(ec, "Error creating directory");

	// Open log file

	std::ofstream log(m_dir / "diricore.log");
	if (not log.is_open())
		throw std::runtime_error("Error opening log file");

	teestream teelog(log, std::clog);

	teelog << "Start processing dirircore\n\n";

	// --------------------------------------------------------------------
	// Create links to fastq files

	fs::create_directory(m_dir / "fastq", ec);
	if (ec)
		throw std::system_error(ec, "Could not create directory");

	for (auto &fq : fastq_files)
	{
		if (fs::exists(m_dir / "fastq" / fq.filename(), ec))
			fs::remove(m_dir / "fastq" / fq.filename(), ec);

		fs::create_symlink(fq, m_dir / "fastq" / fq.filename(), ec);

		if (ec)
			throw std::system_error(ec, "Could not create directory");
	}

	// --------------------------------------------------------------------
	// preprocessing first

	run_process("run_preprocessing", { "--project", m_dir.filename().c_str(), "--diricore-dir", data_dir.c_str(), "--species", species.c_str(), "--adapter", adapter.c_str() }, teelog);

	// --------------------------------------------------------------------
	// Then the alignment

	run_process("run_alignment_with_STAR", { "--project", m_dir.c_str(), "--reference", reference.c_str() }, teelog);

	// --------------------------------------------------------------------
	// subsequence analysis

	teelog << std::string(80, '-') << '\n'
		   << floor<seconds>(std::chrono::system_clock::now()) << '\n'
		   << "Run subsequence analysis with:\n"
		   << "  frame-filter: " << frame_filter << "\n"
		   << "  min-qualitty: " << min_aqual << "\n"
		   << "  transcripts: " << transcript << "\n";

	run_subsequence_analysis(m_dir, transcript, frame_filter, min_aqual, teelog);

	// --------------------------------------------------------------------
	// Collect version info

	run_process("collect_version_info", { (m_dir / "version_info.txt").c_str() }, teelog);

	// --------------------------------------------------------------------
	// Collect statistics

	teelog << std::string(80, '-') << '\n'
		   << floor<seconds>(std::chrono::system_clock::now()) << '\n'
		   << "Collecting statistics\n";

	m_manifest["statistics"] = collect_stats();

	// --------------------------------------------------------------------
	// Write manifest

	std::ofstream manifest_file(m_dir / "manifest.json");
	manifest_file << m_manifest;
	manifest_file.close();

	// --------------------------------------------------------------------

	teelog << "End processing dirircore\n"
		   << floor<seconds>(std::chrono::system_clock::now()) << '\n'
		   << std::string(80, '-') << '\n';
}

json diricore_project::collect_stats() const
{
	std::vector<std::thread> tg;
	json result;

	std::mutex m;
	std::exception_ptr eptr;

	for (fs::directory_iterator i(m_dir / "fastq"); i != fs::directory_iterator(); ++i)
	{
		if (not i->path().string().ends_with(".fastq.gz"))
			continue;

		tg.emplace_back([f = i->path(), &result, &eptr, &m, this]()
			{
				try
				{
					// file base name
					auto f_id = f.filename().string();
					f_id.erase(f_id.end() - 9, f_id.end());
					
					auto log_file = m_dir / "STAR" / f_id / "Log.final.out";
					if (not fs::exists(log_file))
						throw std::runtime_error("STAR log file not found (" + log_file.string() + ")");
					
					gxrio::ifstream in(f);
					if (not in.is_open())
						throw std::runtime_error("Could not open fastq file " + f.string());
					
					uint64_t line_count = 0;
					std::string line;

					while (getline(in, line))
					{
						++line_count;
					}

					if (line_count % 4 != 0)
						throw std::runtime_error("Number of lines in a FastQ file should be a multiple of four");

					// collect from log file

					std::ifstream in_log(log_file);
					if (not in_log)
						throw std::runtime_error("Could not open STAR log file " + log_file.string());
					
					uint64_t clean = 0, mapped = 0;

					while (getline(in_log,line))
					{
						std::smatch m;

						std::regex rx1(R"(Number of input reads\s*\|\s*(\d+))");
						if (std::regex_search(line, m, rx1))
						{
							clean = std::stoull(m[1]);
							continue;
						}

						std::regex rx2(R"(Uniquely mapped reads number\s*\|\s*(\d+))");
						if (std::regex_search(line, m, rx2))
						{
							mapped = std::stoull(m[1]);
							continue;
						}
					}

					std::unique_lock lock(m);
					result.push_back({
							{ "file", f_id },
							{ "raw", line_count / 4 },
							{ "clean", clean },
							{ "mapped", mapped }
						}
					);
				}
				catch (const std::exception &ex)
				{
					std::unique_lock lock(m);
					eptr = std::current_exception();
				} });
	}

	for (auto &ti : tg)
		ti.join();

	if (eptr)
		std::rethrow_exception(eptr);
	
	std::sort(result.begin(), result.end(), [](json &a, json &b) { return a["file"].template get<std::string>() < b["file"].template get<std::string>(); });

	return result;
}

void diricore_project::run_process(const std::string &script, std::vector<char const *> argv,
	std::ostream &log)
{
	using namespace date;
	using namespace std::chrono;
	using namespace std::literals;

	// Extract script first

	mrsrc::istream preprocess_script("scripts/" + script + ".sh");
	if (not preprocess_script)
		throw std::runtime_error("Missing resources");

	std::error_code ec;
	fs::create_directories(m_dir / "scripts", ec);
	if (ec)
		throw std::system_error(ec, "Error creating scripts directory");

	std::string script_file = (m_dir / "scripts" / (script + ".sh")).string();
	std::ofstream os(script_file);
	os << preprocess_script.rdbuf();
	os.close();

	argv.insert(argv.begin(), script_file.c_str());
	argv.insert(argv.begin(), "/bin/bash");

	// Log script
	log << std::string(80, '-') << '\n'
		<< floor<seconds>(std::chrono::system_clock::now()) << '\n'
		<< "Starting script:\n";

	for (bool first = true; auto arg : argv)
		log << (std::exchange(first, false) ? "" : " ") << arg;
	log << "\n";

	// Finish argv
	argv.push_back(nullptr);

	// --------------------------------------------------------------------

	sigset_t new_mask, old_mask;
	sigfillset(&new_mask);
	pthread_sigmask(SIG_BLOCK, &new_mask, &old_mask);
	pthread_sigmask(SIG_SETMASK, &old_mask, 0);

	// Wait for signal indicating time to shut down.
	sigset_t wait_mask;
	sigemptyset(&wait_mask);
	sigaddset(&wait_mask, SIGINT);
	sigaddset(&wait_mask, SIGHUP);
	sigaddset(&wait_mask, SIGQUIT);
	sigaddset(&wait_mask, SIGTERM);
	sigaddset(&wait_mask, SIGCHLD);
	pthread_sigmask(SIG_BLOCK, &wait_mask, 0);

	// sigwait(&wait_mask, &sig);

	// ready to roll
	int ofd[2], err;

	err = pipe2(ofd, O_CLOEXEC);
	if (err < 0)
		throw std::runtime_error("Pipe error: "s + strerror(errno));

	int pid = fork();

	if (pid == 0) // the child
	{
		setpgid(0, 0); // detach from the process group, create new

		close(STDIN_FILENO);

		dup2(ofd[1], STDOUT_FILENO);
		dup2(ofd[1], STDERR_FILENO);
		close(ofd[0]);
		close(ofd[1]);

		closefrom(STDERR_FILENO + 1);

		const char *env[] = { nullptr };
		(void)execve(argv.front(), const_cast<char *const *>(&argv[0]), const_cast<char *const *>(env));
		exit(-1);
	}

	if (pid == -1)
	{
		close(ofd[0]);
		close(ofd[1]);

		throw std::runtime_error("fork failed: "s + strerror(errno));
	}

	close(ofd[1]);

	for (;;)
	{
		char buffer[8192];

		int r = read(ofd[0], buffer, sizeof(buffer));

		if (r <= 0) // keep it simple
			break;

		log.write(buffer, r);
	}

	close(ofd[0]);

	// no zombies please, removed the WNOHANG. the forked application should really stop here.
	int status = 0;
	int r = waitpid(pid, &status, 0);

	pthread_sigmask(SIG_SETMASK, &old_mask, 0);

	if (r == pid and WIFEXITED(status))
		status = WEXITSTATUS(status);

	if (status != 0)
		throw std::runtime_error("Error executing script, result is " + std::to_string(status));
}

// --------------------------------------------------------------------

int main(int argc, char *const argv[])
{
	auto &config = mcfp::config::instance();

	config.set_ignore_unknown(true);

	config.init("diricore [options] projectname input-dir",
		mcfp::make_option("help,h", "Display help message"),
		mcfp::make_option("version", "Print version"),

		mcfp::make_option("config", "Specify a config file"),

		mcfp::make_option<std::string>("data-dir", "Directory containing diricore projects"),

		mcfp::make_option<std::string>("species", "Species to use (human or mouse)"),
		mcfp::make_option<std::string>("adapter", "Adapter sequence to use"),

		mcfp::make_hidden_option<std::string>("reference-human", "Reference genome to use for human"),
		mcfp::make_hidden_option<std::string>("transcripts-human", "Transcripts file to use for human"),

		mcfp::make_hidden_option<std::string>("reference-mouse", "Reference genome to use"),
		mcfp::make_hidden_option<std::string>("transcripts-mouse", "Transcripts file to use"),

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
		std::cout << config << "\n\nThis is a reimplementation of a set of python scripts that was part of diricore.\n\n";
		exit(0);
	}

	if (config.operands().size() != 2)
	{
		std::cerr << config << "\n\nMissing operands (project name, input dir).\n\n";
		exit(1);
	}

	VERBOSE = config.count("verbose");

	// --------------------------------------------------------------------

	try
	{
		config.set_ignore_unknown(true);

		std::error_code ec;
		config.parse_config_file("config", "diricore.conf", { std::filesystem::current_path().string(), CONFIG_PATH }, ec);
		if (ec and ec != mcfp::config_error::config_file_not_found)
			throw std::system_error(ec, "Error parsing config file");

		// --------------------------------------------------------------------

		fs::path diricore_dir = config.get("data-dir");
		if (not fs::is_directory(diricore_dir, ec))
			throw std::system_error(ec, "Diricore data dir not found or not a directory");

		std::vector<fs::path> fastq_files;
		for (auto i = fs::directory_iterator(config.operands().back()); i != fs::directory_iterator(); ++i)
		{
//			if (not i->is_regular_file() or i->is_symlink())
//				continue;

			if (not i->path().filename().string().ends_with(".fastq.gz"))
				continue;

			fastq_files.emplace_back(*i);
		}

		if (fastq_files.empty())
			throw std::runtime_error("No fastq files found in " + config.operands().back());

		// --------------------------------------------------------------------

		diricore_project project(diricore_dir / config.operands().front());

		project.create(config.operands().back(), fastq_files);
	}
	catch (const std::exception &ex)
	{
		std::cerr << "\n\nException: " << ex.what() << '\n';
		exit(1);
	}

	return 0;
}
