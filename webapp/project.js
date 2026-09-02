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

import * as d3 from "d3";
import { Modal } from "bootstrap";

const CODONS = {
	AAA: { order: 35, aa: 'K' },
	AAC: { order: 10, aa: 'N' },
	AAG: { order: 36, aa: 'K' },
	AAU: { order: 11, aa: 'N' },
	ACA: { order: 50, aa: 'T' },
	ACC: { order: 51, aa: 'T' },
	ACG: { order: 52, aa: 'T' },
	ACU: { order: 53, aa: 'T' },
	AGA: { order: 4, aa: 'R' },
	AGC: { order: 44, aa: 'S' },
	AGG: { order: 5, aa: 'R' },
	AGU: { order: 45, aa: 'S' },
	AUA: { order: 26, aa: 'I' },
	AUC: { order: 27, aa: 'I' },
	AUG: { order: 37, aa: 'M' },
	AUU: { order: 28, aa: 'I' },
	CAA: { order: 16, aa: 'Q' },
	CAC: { order: 24, aa: 'H' },
	CAG: { order: 17, aa: 'Q' },
	CAU: { order: 25, aa: 'H' },
	CCA: { order: 40, aa: 'P' },
	CCC: { order: 41, aa: 'P' },
	CCG: { order: 42, aa: 'P' },
	CCU: { order: 43, aa: 'P' },
	CGA: { order: 6, aa: 'R' },
	CGC: { order: 7, aa: 'R' },
	CGG: { order: 8, aa: 'R' },
	CGU: { order: 9, aa: 'R' },
	CUA: { order: 29, aa: 'L' },
	CUC: { order: 30, aa: 'L' },
	CUG: { order: 31, aa: 'L' },
	CUU: { order: 32, aa: 'L' },
	GAA: { order: 18, aa: 'E' },
	GAC: { order: 12, aa: 'D' },
	GAG: { order: 19, aa: 'E' },
	GAU: { order: 13, aa: 'D' },
	GCA: { order: 0, aa: 'A' },
	GCC: { order: 1, aa: 'A' },
	GCG: { order: 2, aa: 'A' },
	GCU: { order: 3, aa: 'A' },
	GGA: { order: 20, aa: 'G' },
	GGC: { order: 21, aa: 'G' },
	GGG: { order: 22, aa: 'G' },
	GGU: { order: 23, aa: 'G' },
	GUA: { order: 57, aa: 'V' },
	GUC: { order: 58, aa: 'V' },
	GUG: { order: 59, aa: 'V' },
	GUU: { order: 60, aa: 'V' },
	UAA: { order: 61, aa: '*' },
	UAC: { order: 55, aa: 'Y' },
	UAG: { order: 62, aa: '*' },
	UAU: { order: 56, aa: 'Y' },
	UCA: { order: 46, aa: 'S' },
	UCC: { order: 47, aa: 'S' },
	UCG: { order: 48, aa: 'S' },
	UCU: { order: 49, aa: 'S' },
	UGA: { order: 63, aa: '*' },
	UGC: { order: 14, aa: 'C' },
	UGG: { order: 54, aa: 'W' },
	UGU: { order: 15, aa: 'C' },
	UUA: { order: 33, aa: 'L' },
	UUC: { order: 38, aa: 'F' },
	UUG: { order: 34, aa: 'L' },
	UUU: { order: 39, aa: 'F' }
}

export class Plot {
	constructor(svg) {
		this.svg = d3.select(svg);

		this.yDomain = [undefined, undefined];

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


		// Other stuff

		const downloadBtn = document.getElementById("download-svg-btn");
		downloadBtn.addEventListener("click", (e) => {
			// get svg source.

			const source = this.getSVGSource();

			//convert svg source to URI data scheme.
			const url = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(source);

			const link = document.createElement("a");
			link.href = url;
			link.download = "diricore-plot.svg";
			document.body.appendChild(link);
			link.click();
			document.body.removeChild(link);
		});

		const optionsBtn = document.getElementById("options-btn");
		const dialogDiv = document.getElementById("optionDialog")
		const dialog = new Modal(dialogDiv)

		const upperLimit = document.getElementById("upper-limit");
		const lowerLimit = document.getElementById("lower-limit");
		const saveBtn = document.getElementById("save-btn")

		dialogDiv.addEventListener('shown.bs.modal', () => {
			upperLimit.focus()
		})

		saveBtn.addEventListener('click', () => {
			const v0 = Number.parseFloat(lowerLimit.value);
			const v1 = Number.parseFloat(upperLimit.value);

			if (v1 !== Number.NaN && v0 !== Number.NaN && v1 > 0 && v0 < 0) {
				this.yDomain[1] = v1;
				this.yDomain[0] = v0;

				dialog.hide();
				this.update();
			}
			else {
				this.yDomain[0] = undefined;
				this.yDomain[1] = undefined;

				alert("Invalid values for limits, upper limit should be > 0 and lower limit < 0")
			}
		})

		optionsBtn.addEventListener('click', () => dialog.show())
	}

	set minReads(value) {
		this._minReads = value;
		this.update();
	}

	get minReads() {
		return this._minReads;
	}

	set lookahead(value) {
		this._lookahead = value;
		this.update();
	}

	get lookahead() {
		return this._lookahead;
	}

	set expProject(value) {
		this._expProject = value;
		this.update();
	}

	set expDataset(value) {
		this._expDataset = value;
		this.update();
	}

	set cntrlProject(value) {
		this._cntrlProject = value;
		this.update();
	}

	set cntrlDataset(value) {
		this._cntrlDataset = value;
		this.update();
	}

	async update() {

		const div = document.getElementById("plot");

		if (this._expProject == null || this._expDataset == null || this._cntrlProject == null || this._cntrlDataset == null) {
			div.classList.remove("has-data");
			return;
		}

		div.classList.add("has-data");

		const fd = new FormData();
		fd.append("min-reads", this._minReads);
		fd.append("lookahead", this._lookahead);
		fd.append("experiment-project", this._expProject);
		fd.append("experiment-dataset", this._expDataset);
		fd.append("control-project", this._cntrlProject);
		fd.append("control-dataset", this._cntrlDataset);

		const data = await fetch('subsequencedata', {
			method: "POST",
			headers: {
				"X-CSRF-Token": _csrf
			},
			body: fd
		}).then(r => {
			if (r.ok)
				return r.json();
			else
				alert(`Error fetching data, status code was ${r.status}`);
		});

		console.log(data);

		const geneCount = document.getElementById("gene-count");
		geneCount.textContent = data.gene_count;

		const shifts = [];

		for (let i = 0; i < 64; ++i) {
			shifts.push({
				x: Object.keys(CODONS)[i],
				y: data.shifts[i]
			});
		}

		const CODON_ORDER = Object.keys(CODONS)
			.sort((a, b) => CODONS[a].order - CODONS[b].order);

		const x = d3.scaleBand()
			.domain(CODON_ORDER)
			.range([0, this.width])
			.padding(0.1);

		const xAxis = d3.axisBottom(x).tickSizeOuter(0);

		const AMINO_ACIDS = [... new Set(CODON_ORDER.map(c => CODONS[c].aa))];

		const aaColor = d3.scaleBand()
			.domain(AMINO_ACIDS)
			.range([0, 1]);
		const barColor = (d) => d3.interpolateViridis(aaColor(CODONS[d.x].aa))

		this.gX.call(xAxis).selectAll("text")
			.style("text-anchor", "end")
			.attr("dx", "-.8em")
			.attr("dy", ".15em")
			.attr("transform", "rotate(-65)");;

		const domain = [this.yDomain[0], this.yDomain[1]];
		const d = d3.extent(data.shifts)

		if (domain[0] === undefined)
			domain[0] = Math.min(d[0] - 0.25, -2)

		if (domain[1] === undefined)
			domain[1] = Math.max(d[1] + 0.25, 2)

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
			.text(d => CODONS[d.x].aa)

		label.exit()
			.remove();

		// jackknife

		this.calculateJackknifeScores(shifts);
	}

	calculateJackknifeScores(shifts) {
		console.log(shifts);

		const data = shifts.map(shift => shift.y);
		const N = data.length;

		function cz(i) {
			const t = data.slice();
			const v = t.splice(i, 1);
			const avg = t.reduce((a, b) => a + b, 0) / t.length;
			const sd = Math.sqrt(t.reduce((a, b) => a + (b - avg) * (b - avg), 0) / t.length);
			const zscore = (v - avg) / sd;

			return {
				v: v[0],
				avg: avg,
				sd: sd,
				zscore: zscore
			}
		}

		const tbody = document.getElementById("z-scores");
		const templ = document.getElementById("codon-template");
		const fmt = d3.format(".2f");

		const rows = shifts.map((shift, i) => {
			const sz = cz(i);
			const clone = templ.content.cloneNode(true);
			const td = clone.querySelectorAll("td");
			td[0].textContent = `${shift.x} (${CODONS[shift.x].aa})`;
			td[1].textContent = fmt(shift.y);
			td[2].textContent = fmt(sz.avg);
			td[3].textContent = fmt(sz.sd);
			td[4].textContent = fmt(sz.zscore);
			// return [clone, sz.zscore];
			return [clone, CODONS[shift.x].order]
		}).sort((a, b) => Math.abs(a[1]) > Math.abs(b[1]))
			.map(a => a[0]);

		tbody.replaceChildren(...rows);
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
