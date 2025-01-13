
// CODONS in the order in which they are provided by the server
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

let my_codons = {};

for (let c of CODONS) {
	// console.log(`"${c}": { order: ${CODON_ORDER.indexOf(c) }, aa: "${CODON_MAP.get(c)}" }`);
	my_codons[c] = {
		order: CODON_ORDER.indexOf(c),
		aa: CODON_MAP.get(c)
	}
}

console.log(my_codons)
console.log(Object.keys(my_codons))