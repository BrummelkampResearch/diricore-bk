// import Dropzone from 'dropzone';
import './style.scss';

// async function loadProject(projectId) {
// 	const data = await fetch(`data?project=${projectId}`);



// 	console.log(data);
// }


window.addEventListener("load", () => {
	const projectList = document.getElementById("projectList");
	projectList.addEventListener("change", () => {
		window.location = `project?id=${projectList.value}`;
	})
})