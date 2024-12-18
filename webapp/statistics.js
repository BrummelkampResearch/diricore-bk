// import Dropzone from 'dropzone';
import './style.scss';

window.addEventListener("load", () => {
	const projectList = document.getElementById("projectList");
	projectList.addEventListener("change", () => {
		window.location = `statistics?id=${projectList.value}`;
	})
})