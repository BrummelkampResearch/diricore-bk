// import Dropzone from 'dropzone';
import './style.scss';

window.addEventListener("load", () => {
	const projectList = document.getElementById("projectList");
	projectList.addEventListener("change", () => {
		window.location = `project?id=${projectList.value}`;
	})
})