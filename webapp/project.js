// import Dropzone from 'dropzone';
import './style.scss';

import * as d3 from "d3";

const CODONS = [
	"AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT", "AGA", "AGC", "AGG", "AGT", "ATA", "ATC", "ATG", "ATT",
	"CAA", "CAC", "CAG", "CAT", "CCA", "CCC", "CCG", "CCT", "CGA", "CGC", "CGG", "CGT", "CTA", "CTC", "CTG", "CTT",
	"GAA", "GAC", "GAG", "GAT", "GCA", "GCC", "GCG", "GCT", "GGA", "GGC", "GGG", "GGT", "GTA", "GTC", "GTG", "GTT",
	"TAA", "TAC", "TAG", "TAT", "TCA", "TCC", "TCG", "TCT", "TGA", "TGC", "TGG", "TGT", "TTA", "TTC", "TTG", "TTT"
];

const CODON_ORDER = [
	'GCA', 'GCC', 'GCG', 'GCT', 'AGA', 'AGG', 'CGA', 'CGC', 'CGG', 'CGT', 'AAC', 'AAT', 'GAC', 'GAT', 'TGC', 'TGT',
	'CAA', 'CAG', 'GAA', 'GAG', 'GGA', 'GGC', 'GGG', 'GGT', 'CAC', 'CAT', 'ATA', 'ATC', 'ATT', 'CTA', 'CTC', 'CTG',
	'CTT', 'TTA', 'TTG', 'AAA', 'AAG', 'ATG', 'TTC', 'TTT', 'CCA', 'CCC', 'CCG', 'CCT', 'AGC', 'AGT', 'TCA', 'TCC',
	'TCG', 'TCT', 'ACA', 'ACC', 'ACG', 'ACT', 'TGG', 'TAC', 'TAT', 'GTA', 'GTC', 'GTG', 'GTT', 'TAA', 'TAG', 'TGA'
];

const CODON_MAP = new Map();
CODON_MAP.set('TTT',/* Phe */ 'F');
CODON_MAP.set('TTC',/* Phe */ 'F');
CODON_MAP.set('TTA',/* Leu */ 'L');
CODON_MAP.set('TTG',/* Leu */ 'L');
CODON_MAP.set('CTT',/* Leu */ 'L');
CODON_MAP.set('CTC',/* Leu */ 'L');
CODON_MAP.set('CTA',/* Leu */ 'L');
CODON_MAP.set('CTG',/* Leu */ 'L');
CODON_MAP.set('ATT',/* Ile */ 'I');
CODON_MAP.set('ATC',/* Ile */ 'I');
CODON_MAP.set('ATA',/* Ile */ 'I');
CODON_MAP.set('ATG',/* Met */ 'M');
CODON_MAP.set('GTT',/* Val */ 'V');
CODON_MAP.set('GTC',/* Val */ 'V');
CODON_MAP.set('GTA',/* Val */ 'V');
CODON_MAP.set('GTG',/* Val */ 'V');
CODON_MAP.set('TCT',/* Ser */ 'S');
CODON_MAP.set('TCC',/* Ser */ 'S');
CODON_MAP.set('TCA',/* Ser */ 'S');
CODON_MAP.set('TCG',/* Ser */ 'S');
CODON_MAP.set('CCT',/* Pro */ 'P');
CODON_MAP.set('CCC',/* Pro */ 'P');
CODON_MAP.set('CCA',/* Pro */ 'P');
CODON_MAP.set('CCG',/* Pro */ 'P');
CODON_MAP.set('ACT',/* Thr */ 'T');
CODON_MAP.set('ACC',/* Thr */ 'T');
CODON_MAP.set('ACA',/* Thr */ 'T');
CODON_MAP.set('ACG',/* Thr */ 'T');
CODON_MAP.set('GCT',/* Ala */ 'A');
CODON_MAP.set('GCC',/* Ala */ 'A');
CODON_MAP.set('GCA',/* Ala */ 'A');
CODON_MAP.set('GCG',/* Ala */ 'A');
CODON_MAP.set('TAT',/* Tyr */ 'Y');
CODON_MAP.set('TAC',/* Tyr */ 'Y');
CODON_MAP.set('TAA',/* STOP */ '*');
CODON_MAP.set('TAG',/* STOP */ '*');
CODON_MAP.set('CAT',/* His */ 'H');
CODON_MAP.set('CAC',/* His */ 'H');
CODON_MAP.set('CAA',/* Gln */ 'Q');
CODON_MAP.set('CAG',/* Gln */ 'Q');
CODON_MAP.set('AAT',/* Asn */ 'N');
CODON_MAP.set('AAC',/* Asn */ 'N');
CODON_MAP.set('AAA',/* Lys */ 'K');
CODON_MAP.set('AAG',/* Lys */ 'K');
CODON_MAP.set('GAT',/* Asp */ 'D');
CODON_MAP.set('GAC',/* Asp */ 'D');
CODON_MAP.set('GAA',/* Glu */ 'E');
CODON_MAP.set('GAG',/* Glu */ 'E');
CODON_MAP.set('TGT',/* Cys */ 'C');
CODON_MAP.set('TGC',/* Cys */ 'C');
CODON_MAP.set('TGA',/* STOP */ '*');
CODON_MAP.set('TGG',/* Trp */ 'W');
CODON_MAP.set('CGT',/* Arg */ 'R');
CODON_MAP.set('CGC',/* Arg */ 'R');
CODON_MAP.set('CGA',/* Arg */ 'R');
CODON_MAP.set('CGG',/* Arg */ 'R');
CODON_MAP.set('AGT',/* Ser */ 'S');
CODON_MAP.set('AGC',/* Ser */ 'S');
CODON_MAP.set('AGA',/* Arg */ 'R');
CODON_MAP.set('AGG',/* Arg */ 'R');
CODON_MAP.set('GGT',/* Gly */ 'G');
CODON_MAP.set('GGC',/* Gly */ 'G');
CODON_MAP.set('GGA',/* Gly */ 'G');
CODON_MAP.set('GGG',/* Gly */ 'G');

const AMINO_ACIDS = [
	'A', 'R', 'N', 'D', 'C',
	'Q', 'E', 'G', 'H', 'I',
	'L', 'K', 'M', 'F', 'P',
	'S', 'T', 'W', 'Y', 'V',
	'*'
]


class Plot {
	constructor(svg) {
		this.svg = d3.select(svg);

		this.dataset_id = null;
		this.control_id = null;

		// const plotContainerNode = this.svg.node();
		const bBoxWidth = 1024; //plotContainerNode.clientWidth;
		const bBoxHeight = 600; //plotContainerNode.clientHeight;

		this.margin = { top: 30, right: 50, bottom: 40, left: 50 };
		this.width = bBoxWidth - this.margin.left - this.margin.right;
		this.height = bBoxHeight - this.margin.top - this.margin.bottom;

		this.defs = this.svg.append('defs');

		this.defs
			.append("svg:clipPath")
			.attr("id", "clip")
			.append("svg:rect")
			.attr("x", 1)
			.attr("y", 1)
			.attr("width", this.width - 2)
			.attr("height", this.height - 2);

		this.svg.append("text")
			.attr("class", "x axis-label")
			.attr("text-anchor", "end")
			.attr("x", this.width + this.margin.left)
			.attr("y", this.height + this.margin.top + this.margin.bottom)
			.text("Codon");

		this.svg.append("text")
			.attr("class", "y axis-label")
			.attr("text-anchor", "end")
			.attr("x", -this.margin.top)
			.attr("y", 6)
			.attr("dy", ".75em")
			.attr("transform", "rotate(-90)")
			.text("Subsequence Shift");

		this.g = this.svg.append("g")
			.attr("transform", "translate(" + this.margin.left + "," + this.margin.top + ")");

		this.gX = this.g.append("g")
			.attr("class", "axis axis--x")
			.attr("transform", "translate(0," + this.height + ")");

		this.gY = this.g.append("g")
			.attr("class", "axis axis--y");

		this.plot = this.g.append("g")
			.attr("class", "plot")
			.attr("width", this.width)
			.attr("height", this.height)
			.attr("clip-path", "url(#clip)");

		this.plotData = this.plot.append('g')
			.attr("width", this.width)
			.attr("height", this.height);
	}

	selectDataset(id) {
		this.dataset_id = id;
		this.update();
	}

	selectControl(id) {
		this.control_id = id;
		this.update();
	}

	async update() {
		const div = document.getElementById("plot");

		if (this.dataset_id === null || this.control_id === null || this.control_id === this.dataset_id) {
			div.classList.remove("has-data");
			return;
		}

		div.classList.add("has-data");

		const minReads = document.getElementById("min-reads");
		const min_reads = minReads.value;

		let lookahead = 3;
		if (document.getElementById("btn-3").checked)
			lookahead = 3;
		else if (document.getElementById("btn-4").checked)
			lookahead = 4;
		else if (document.getElementById("btn-5").checked)
			lookahead = 5;
		else if (document.getElementById("btn-6").checked)
			lookahead = 6;

		const data = await fetch(`subsequencedata?project=${project_id}&dataset=${this.dataset_id}&control=${this.control_id}&min-reads=${min_reads}&lookahead=${lookahead}`)
			.then(r => {
				if (r.ok)
					return r.json();
				else
					throw `Error fetching data, status code was ${r.status}`;
			});

		console.log(data);

		const geneCount = document.getElementById("gene-count");
		geneCount.textContent = data.gene_count;

		const shifts = [];

		for (let i = 0; i < 64; ++i)
			if (CODON_ORDER.indexOf(CODONS[i]) >= 0) {
				shifts.push({
					x: CODONS[i],
					y: data.shifts[i]
				});
			}
		//

		const x = d3.scaleBand()
			.domain(CODON_ORDER)
			.range([0, this.width])
			.padding(0.1);

		const xAxis = d3.axisBottom(x).tickSizeOuter(0);

		const aaColor = d3.scaleBand()
			.domain(AMINO_ACIDS)
			.range([0, 1]);
		const barColor = (d) => d3.interpolateViridis(aaColor(CODON_MAP.get(d.x)))


		this.gX.call(xAxis).selectAll("text")
			.style("text-anchor", "end")
			.attr("dx", "-.8em")
			.attr("dy", ".15em")
			.attr("transform", "rotate(-65)");;

		const domain = [d3.min(data.shifts) - 0.5, d3.max(data.shifts) + 0.5];
		if (domain[0] > -2)
			domain[0] = -2;
		if (domain[1] < 2)
			domain[1] = 2;

		const y = d3.scaleLinear()
			.domain(domain).nice()
			.range([this.height, 0]);

		const yAxis = d3.axisLeft(y).tickSizeOuter(0);
		this.gY.call(yAxis);

		const bar = this.plotData.selectAll("rect")
			.data(shifts)

		bar.enter()
			.append("rect")
			.attr("fill", d => barColor(d))
			.merge(bar)
			.transition()
			.duration(250)
			.attr("x", d => x(d.x))
			.attr("y", d => y(d.y < 0 ? 0 : d.y))
			.attr("height", d => Math.abs(y(0) - y(d.y)))
			.attr("width", x.bandwidth());

		bar.exit()
			.remove();


		const label = this.plotData.selectAll("text")
			.data(shifts)

		label.enter()
			.append("text")
			.style("text-anchor", "middle")
			.style("font-size", "small")
			.merge(label)
			.transition()
			.duration(250)
			.attr("x", d => x(d.x) + x.bandwidth() / 2)
			.attr("y", d => y(d.y))
			.attr("dy", d => d.y > 0 ? "-0.25em" : "1em")
			.text(d => CODON_MAP.get(d.x))

		label.exit()
			.remove();

	}

	getSVGSource() {
		const svg = this.svg.node();
		const serializer = new XMLSerializer();
		let source = serializer.serializeToString(svg);

		// add name spaces.
		if (!source.match(/^<svg[^>]+xmlns="http:\/\/www\.w3\.org\/2000\/svg"/))
			source = source.replace(/^<svg/, '<svg xmlns="http://www.w3.org/2000/svg"');
		if (!source.match(/^<svg[^>]+"http:\/\/www\.w3\.org\/1999\/xlink"/))
			source = source.replace(/^<svg/, '<svg xmlns:xlink="http://www.w3.org/1999/xlink"');

		// add xml declaration
		return '<?xml version="1.0" standalone="no"?>\r\n' + source;
	}
}

let plot;


window.addEventListener("load", () => {

	const svg = document.getElementById("plot-svg");

	plot = new Plot(svg);

	const datasetList = document.getElementById("datasetList");
	const controlList = document.getElementById("controlList");

	datasetList.addEventListener("change", () => {
		plot.selectDataset(datasetList.value === "Choose..." ? null : datasetList.value);
	})

	controlList.addEventListener("change", () => {
		plot.selectControl(controlList.value === "Choose..." ? null : controlList.value);
	})

	datasetList.value = 'Choose...';
	controlList.value = 'Choose...';

	const minReads = document.getElementById("min-reads");
	minReads.addEventListener("change", () => {
		plot.update();
	})

	for (let i = 3; i <= 6; ++i) {
		const btn = document.getElementById(`btn-${i}`);
		btn.addEventListener("click", () => { plot.update(); })
	}

	// const projectList = document.getElementById("projectList");
	// projectList.addEventListener("change", () => {
	// 	window.location = `project?id=${projectList.value}`;
	// })

	// download svg

	const downloadBtn = document.getElementById("download-svg-btn");
	downloadBtn.addEventListener("click", (e) => {
		// get svg source.

		const source = plot.getSVGSource();

		//convert svg source to URI data scheme.
		const url = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(source);

		const link = document.createElement("a");
		link.href = url;
		link.download = "diricore-plot.svg";
		document.body.appendChild(link);
		link.click();
		document.body.removeChild(link);
	});
})