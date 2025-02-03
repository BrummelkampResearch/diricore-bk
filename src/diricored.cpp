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

#include <mcfp/mcfp.hpp>

#include <zeep/crypto.hpp>
#include <zeep/http/daemon.hpp>
#include <zeep/http/html-controller.hpp>
#include <zeep/http/login-controller.hpp>
#include <zeep/http/rest-controller.hpp>
#include <zeep/json/serializer.hpp>

#include <archive.h>
#include <archive_entry.h>

#include "config.hpp"
#include "db-connection.hpp"
#include "mrsrc.hpp"
#include "revision.hpp"
#include "subseq-analysis.hpp"
#include "user-service.hpp"

#include <condition_variable>
#include <iostream>
#include <mutex>
#include <queue>
#include <thread>

namespace fs = std::filesystem;

// --------------------------------------------------------------------

struct Project
{
	std::string name;
	std::vector<std::string> datasets;

	template <typename Archive>
	void serialize(Archive &ar, unsigned long version)
	{
		ar &zeep::name_value_pair("name", name) & zeep::name_value_pair("datasets", datasets);
	}
};

// --------------------------------------------------------------------

class diricore_web_controller : public zeep::http::html_controller
{
  public:
	diricore_web_controller()
	{
		auto &config = mcfp::config::instance();

		m_diricore_dir = config.get("data-dir");

		map_get("", &diricore_web_controller::index);

		map_post("subsequencedata", &diricore_web_controller::subsequencedata,
			"experiment-project", "experiment-dataset",
			"control-project", "control-dataset",
			"min-reads", "lookahead");
		map_get("statistics", &diricore_web_controller::get_statistics, "id");

		map_get("project/{project_id}/datasets", &diricore_web_controller::get_datasets, "project_id");

		mount("{dist,fonts,images,favicon}/**", &diricore_web_controller::handle_file);
	}

	void init_scope(zeep::http::scope &scope)
	{
		using json = zeep::json::element;

		std::vector<Project> projects;

		for (auto pi = fs::directory_iterator(m_diricore_dir); pi != fs::directory_iterator(); ++pi)
		{
			if (not pi->is_directory())
				continue;

			std::error_code ec;
			if (not fs::exists(pi->path() / "frames.h5"))
				continue;

			projects.emplace_back(pi->path().filename().string());
		}

		json j_projects;
		to_element(j_projects, projects);
		scope.put("projects", j_projects);
	}

	zeep::http::reply index(const zeep::http::scope &scope);
	zeep::http::reply get_datasets(const zeep::http::scope &scope, const std::string &project_id);
	zeep::http::reply subsequencedata(const zeep::http::scope &scope,
		const std::string &experiment_project_id, const std::string &experiment_dataset_id,
		const std::string &control_project_id, const std::string &control_dataset_id,
		int min_reads, int lookahead);

	zeep::http::reply get_statistics(const zeep::http::scope &scope, std::optional<std::string> project_id);
	// zeep::http::reply stats_data(const zeep::http::scope &scope, const std::string &project_id);

  private:
	fs::path m_diricore_dir;
};

zeep::http::reply diricore_web_controller::index(const zeep::http::scope &scope)
{
	zeep::http::scope sub(scope);

	return get_template_processor().create_reply_from_template("index", sub);
}

zeep::http::reply diricore_web_controller::get_datasets(const zeep::http::scope &scope, const std::string &project_id)
{
	using json = zeep::json::element;

	auto dir = m_diricore_dir / project_id;
	json l;

	for (auto di = fs::directory_iterator(dir / "STAR"); di != fs::directory_iterator(); ++di)
	{
		if (not di->is_directory())
			continue;

		l.emplace_back(di->path().filename().string());
	}

	zeep::http::reply r;
	r.set_content(l);
	return r;
}

zeep::http::reply diricore_web_controller::get_statistics(const zeep::http::scope &scope, std::optional<std::string> id)
{
	zeep::http::scope sub(scope);

	if (id)
	{
		auto m_file = m_diricore_dir / *id / "manifest.json";

		std::ifstream in(m_file);
		if (not in.is_open())
			throw std::runtime_error("Could not open manifest file for project " + *id);

		zeep::json::element e;
		zeep::json::parse_json(in, e);

		sub.put("project_id", *id);
		sub.put("project", e);
	}

	return get_template_processor().create_reply_from_template("statistics", sub);
}

zeep::http::reply diricore_web_controller::subsequencedata(const zeep::http::scope &scope,
	const std::string &experiment_project_id, const std::string &experiment_dataset_id,
	const std::string &control_project_id, const std::string &control_dataset_id,
	int min_reads, int lookahead)
{
	zeep::json::element data;
	auto sssd = load_subsequence_shift_data(
		m_diricore_dir / experiment_project_id, experiment_dataset_id,
		m_diricore_dir / control_project_id, control_dataset_id,
		min_reads, lookahead);
	to_element(data, sssd);

	zeep::http::reply result{ zeep::http::ok };
	result.set_content(data);
	return result;
}

// --------------------------------------------------------------------

int main(int argc, char *const argv[])
{
	int result = 0;

	auto &config = mcfp::config::instance();

	config.set_ignore_unknown(true);

	config.init("diricored [options] command",
		mcfp::make_option("help,h", "Display help message"),
		mcfp::make_option("verbose,v", "Verbose output"),
		mcfp::make_option("version", "Show version information"),

		mcfp::make_option("config", "Specify a config file"),

		mcfp::make_option<std::string>("data-dir", "Diricore data directory"),

		mcfp::make_option<std::string>("address", "0.0.0.0", "External address"),
		mcfp::make_option<uint16_t>("port", 3001, "Port to listen to"),
		mcfp::make_option("no-daemon,F", "Do not fork into background"),
		mcfp::make_option<std::string>("user,u", "www-data", "User to run the daemon"),

		mcfp::make_option<std::string>("context", "The external address for this service"),
		mcfp::make_option<std::string>("secret", "Secret hashed used in user authentication"),

		mcfp::make_option<std::string>("db-host", "Database host"),
		mcfp::make_option<std::string>("db-port", "Database port"),
		mcfp::make_option<std::string>("db-dbname", "Database name"),
		mcfp::make_option<std::string>("db-user", "Database user name"),
		mcfp::make_option<std::string>("db-password", "Database password")

		//

	);

	std::error_code ec;
	config.parse(argc, argv, ec);
	if (ec)
	{
		std::cerr << "Error parsing arguments: " << ec.message() << "\n";
		return 1;
	}

	if (config.has("version"))
	{
		write_version_string(std::cout, config.has("verbose"));
		return 0;
	}

	if (config.operands().size() != 1 or config.has("help"))
	{
		std::cout << config << "\n"
				  << R"(
Command should be either:

    start     start a new server
    stop      stop a running server
    status    get the status of a running server
    reload    restart a running server with new options
)";

		return config.has("help") ? 0 : 1;
	}

	config.set_ignore_unknown(true);

	config.parse_config_file("config", "diricore.conf", { std::filesystem::current_path().string(), CONFIG_PATH }, ec);
	if (ec)
	{
		std::cerr << "Error parsing config file: " << ec.message() << " at option " << std::quoted(config.get_last_option()) << "\n";
		return 1;
	}

	// --------------------------------------------------------------------

	if (not config.has("db-dbname"))
	{
		std::cerr << "Missing db name in configuration\n";
		exit(1);
	}

	std::vector<std::string> vConn;
	for (std::string opt : { "db-host", "db-port", "db-dbname", "db-user", "db-password" })
	{
		if (config.count(opt) == 0)
			continue;

		vConn.push_back(opt.substr(3) + "=" + config.get(opt));
	}

	db_connection::init(zeep::join(vConn, " "));

	// Try db connection
	try
	{
		pqxx::work t(db_connection::instance().get_connection());
	}
	catch (const std::exception &e)
	{
		std::cerr << e.what() << '\n';
		exit(1);
	}

	user_service::init();

	std::string secret;
	if (config.has("secret"))
		secret = config.get("secret");
	else
	{
		secret = zeep::encode_base64(zeep::random_hash());
		std::cerr << "starting with created secret " << secret << '\n';
	}

	// --------------------------------------------------------------------

	zeep::http::daemon server([&config, secret]()
		{
			auto sc = new zeep::http::security_context(secret, user_service::instance());
			sc->add_rule("/dist/**", {});
			sc->add_rule("/{login,logout}", {});
			sc->add_rule("/", {"USER"});
			sc->add_rule("/statistics", {"USER"});

			sc->set_validate_csrf(true);

			auto s = new zeep::http::server(sc, "docroot");

			// data_service::init();

			s->add_error_handler(new db_error_handler());
			s->add_controller(new zeep::http::login_controller());

			if (config.has("context"))
				s->set_context_name(config.get("context"));

			s->add_controller(new user_service_html_controller());

#ifndef NDEBUG
			s->set_template_processor(new zeep::http::file_based_html_template_processor("docroot"));
#else
			s->set_template_processor(new zeep::http::rsrc_based_html_template_processor());
#endif
			// s->add_controller(new ab_rest_controller());
			s->add_controller(new diricore_web_controller());

			return s; },
		"diricore");

	std::string command = config.operands().front();

	if (command == "start")
	{
		std::string address = config.get("address");
		uint16_t port = config.get<uint16_t>("port");

		if (address.find(':') != std::string::npos)
			std::cout << "starting server at http://[" << address << "]:" << port << '/' << "\n";
		else
			std::cout << "starting server at http://" << address << ':' << port << '/' << "\n";

		if (config.has("no-daemon"))
			result = server.run_foreground(address, port);
		else
		{
			std::string user = config.get("user");
			result = server.start(address, port, 2, user);
		}
	}
	else if (command == "stop")
		result = server.stop();
	else if (command == "status")
		result = server.status();
	else if (command == "reload")
		result = server.reload();
	else
	{
		std::cerr << "Invalid command\n";
		result = 1;
	}

	return result;
}