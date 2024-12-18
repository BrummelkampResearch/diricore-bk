const { CleanWebpackPlugin } = require('clean-webpack-plugin');
const path = require('path');
const MiniCssExtractPlugin = require('mini-css-extract-plugin');

const SCRIPTS = __dirname + "/webapp/";
const DEST = __dirname + "/docroot/scripts/";

module.exports = (env) => {

	const PRODUCTION = env != null && env.PRODUCTION;

	const webpackConf = {
		entry: {
			index: SCRIPTS + "index.js",
			project: SCRIPTS + "project.js",
			statistics: SCRIPTS + "statistics.js"
		},
		
		devServer: {
			static: './docroot',
			watchFiles: ['webapp/*.js']
		},

		// watch: true,

		output: {
			path: DEST,
			crossOriginLoading: 'anonymous'
		},

		module: {
			rules: [
				{
					test: /\.js/,
					exclude: /node_modules/,
					use: {
						loader: "babel-loader",
						options: {
							presets: ['@babel/preset-env']
						}
					}
				},

				{
					test: /\.(sa|sc|c)ss$/i,
					use: [
						PRODUCTION ? MiniCssExtractPlugin.loader : "style-loader",
						"css-loader",
						"postcss-loader",
						"sass-loader"
					]
				},

				{
					test: /\.woff(2)?(\?v=[0-9]\.[0-9]\.[0-9])?$/,
					include: path.resolve(__dirname, './node_modules/bootstrap-icons/font/fonts'),
					type: 'asset/resource',
					generator: {
						filename: '../fonts/[name][ext]'
					}
				}
			]
		},

		resolve: {
			extensions: ['.js', '.css', '.scss'],
		},

		optimization: { minimizer: [] },

		target: 'web',

		plugins: []
	};

	if (PRODUCTION) {
		webpackConf.mode = "production";

		webpackConf.plugins.push(
			new CleanWebpackPlugin({
				verbose: true
			}),
			new MiniCssExtractPlugin({})
		);

		// webpackConf.optimization.minimizer.push(
		// 	new TerserPlugin({ /* additional options here */ }),
		// 	new UglifyJsPlugin({ parallel: 4 })
		// );
	} else {
		webpackConf.mode = "development";
		webpackConf.devtool = 'source-map';
		// webpackConf.plugins.push(new webpack.optimize.AggressiveMergingPlugin())
	}

	return webpackConf;
};
