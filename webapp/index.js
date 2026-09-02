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

import { Plot } from "./project.js";

async function updateProject(plot, projectList) {
	const data = await fetch(`project/${projectList.value}/datasets`,
		{
			headers: {
				"X-CSRF-Token": _csrf
			}
		}
	);
	const datasets = await data.json();

	const options = [];
	options.push(document.createElement("option"));
	options[0].value = "Choose...";
	options[0].innerHTML = "Choose...";

	datasets.forEach(d => {
		const option = document.createElement("option");
		option.value = d;
		option.innerHTML = d;
		options.push(option);
	});

	let ds;
	switch (projectList.dataset.kind) {
		case 'experiment':
			ds = document.querySelector(".experiment select.dataset");
			plot.expDataset = null;
			plot.expProject = projectList.value;
			break;

		case 'control':
			ds = document.querySelector(".control select.dataset");
			plot.cntrlDataset = null;
			plot.cntrlProject = projectList.value;
			break;
	}

	ds.replaceChildren(...options);
}

window.addEventListener("load", () => {
	const svg = document.getElementById("plot-svg");

	const plot = new Plot(svg);

	[...document.querySelectorAll("select.project")]
		.forEach(pl => {
			pl.addEventListener("change", (e) => updateProject(plot, pl));
			pl.dispatchEvent(new Event("change"));
		});

	[...document.querySelectorAll("select.dataset")]
		.forEach(sl => sl.addEventListener("change", () => {
			switch (sl.dataset.kind) {
				case "experiment":
					plot.expDataset = sl.value;
					break;

				case "control":
					plot.cntrlDataset = sl.value;
					break;
			}
		}));

	const minReads = document.getElementById("min-reads");
	plot.minReads = minReads.value;
	minReads.addEventListener("change", () => {
		plot.minReads = minReads.value;
	});

	[...document.querySelectorAll("input.lookahead")]
		.forEach(btn => {
			btn.addEventListener("click", () => plot.lookahead = btn.dataset.value);
			if (btn.hasAttribute("checked"))
				plot.lookahead = btn.dataset.value;
		});
})