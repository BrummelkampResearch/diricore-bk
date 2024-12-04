// import Dropzone from 'dropzone';
import './style.scss';

import * as d3 from "d3";

class Plot {
	constructor(svg)
	{
		this.svg = d3.select(svg);

		this.dataset_id = null;
		this.control_id = null;

		// const plotContainerNode = this.svg.node();
		const bBoxWidth = 1024; //plotContainerNode.clientWidth;
		const bBoxHeight = 600; //plotContainerNode.clientHeight;

		this.margin = { top: 30, right: 50, bottom: 30, left: 50 };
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

		if (this.dataset_id === null || this.control_id === null)
		{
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

		const data = await fetch(`subsequencedata?project=${project_id}&dataset=${this.dataset_id}&control=${this.control_id}&min-reads=${min_reads}&lookahead=${lookahead}`);

		console.log(data);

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
		plot.selectControl(controlList.value === "Choose..." ? null : datasetList.value);
	})	

	datasetList.value = 'Choose...';
	controlList.value = 'Choose...';

	// const projectList = document.getElementById("projectList");
	// projectList.addEventListener("change", () => {
	// 	window.location = `project?id=${projectList.value}`;
	// })
})