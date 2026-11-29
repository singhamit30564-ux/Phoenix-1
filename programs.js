/* PHYLIP reference catalog. implemented means a documented JS subset, not parity. */
(function(root) {
  const programs = [
  {
    "id": "dnaml",
    "category": "DNA",
    "description": "JC69 DNA likelihood (small datasets)",
    "implemented": true
  },
  {
    "id": "dnamlk",
    "category": "DNA",
    "description": "Clock-constrained JC69 DNA likelihood",
    "implemented": true
  },
  {
    "id": "dnapars",
    "category": "DNA",
    "description": "DNA parsimony: exhaustive or stepwise + NNI",
    "implemented": true
  },
  {
    "id": "dnapenny",
    "category": "DNA",
    "description": "Exact exhaustive DNA parsimony",
    "implemented": true
  },
  {
    "id": "dnacomp",
    "category": "DNA",
    "description": "Maximum compatible DNA-character search",
    "implemented": true
  },
  {
    "id": "dnainvar",
    "category": "DNA",
    "description": "JC69 quartet pair-correlation invariants",
    "implemented": true
  },
  {
    "id": "dnadist",
    "category": "Distances",
    "description": "DNA distance matrices",
    "implemented": true
  },
  {
    "id": "proml",
    "category": "Proteins",
    "description": "Poisson-20 protein likelihood",
    "implemented": true
  },
  {
    "id": "promlk",
    "category": "Proteins",
    "description": "Clock-constrained Poisson-20 protein likelihood",
    "implemented": true
  },
  {
    "id": "protpars",
    "category": "Proteins",
    "description": "Standard-code protein parsimony",
    "implemented": true
  },
  {
    "id": "protdist",
    "category": "Distances",
    "description": "Protein distance matrices",
    "implemented": true
  },
  {
    "id": "restdist",
    "category": "Distances",
    "description": "Shared restriction-site distance approximation",
    "implemented": true
  },
  {
    "id": "restml",
    "category": "Other data",
    "description": "Unascertained recognition-site likelihood",
    "implemented": true
  },
  {
    "id": "fitch",
    "category": "Distances",
    "description": "Unweighted nonnegative least-squares tree search",
    "implemented": true
  },
  {
    "id": "kitsch",
    "category": "Distances",
    "description": "Clock-constrained ordinary least-squares trees",
    "implemented": true
  },
  {
    "id": "neighbor",
    "category": "Distances",
    "description": "Neighbor joining and UPGMA",
    "implemented": true
  },
  {
    "id": "gendist",
    "category": "Distances",
    "description": "Single-locus gene-frequency distances",
    "implemented": true
  },
  {
    "id": "contml",
    "category": "Other data",
    "description": "Independent Brownian continuous-trait likelihood",
    "implemented": true
  },
  {
    "id": "contrast",
    "category": "Other data",
    "description": "Standardized independent contrasts",
    "implemented": true
  },
  {
    "id": "pars",
    "category": "Discrete traits",
    "description": "Ordered or unordered multistate parsimony",
    "implemented": true
  },
  {
    "id": "mix",
    "category": "Discrete traits",
    "description": "Unordered or irreversible binary parsimony",
    "implemented": true
  },
  {
    "id": "penny",
    "category": "Discrete traits",
    "description": "Exact exhaustive binary parsimony",
    "implemented": true
  },
  {
    "id": "move",
    "category": "Interactive",
    "description": "Binary parsimony topology scoring and NNI",
    "implemented": true
  },
  {
    "id": "dollop",
    "category": "Discrete traits",
    "description": "Single-gain Dollo binary parsimony",
    "implemented": true
  },
  {
    "id": "dolpenny",
    "category": "Discrete traits",
    "description": "Exact exhaustive Dollo parsimony",
    "implemented": true
  },
  {
    "id": "dolmove",
    "category": "Interactive",
    "description": "Dollo topology scoring and NNI",
    "implemented": true
  },
  {
    "id": "clique",
    "category": "Discrete traits",
    "description": "Maximum pairwise-compatible binary-character subset",
    "implemented": true
  },
  {
    "id": "factor",
    "category": "Utilities",
    "description": "Ordered additive threshold coding",
    "implemented": true
  },
  {
    "id": "seqboot",
    "category": "Utilities",
    "description": "Bootstrap, jackknife and permutation datasets",
    "implemented": true
  },
  {
    "id": "consense",
    "category": "Trees",
    "description": "Consensus trees",
    "implemented": true
  },
  {
    "id": "treedist",
    "category": "Trees",
    "description": "Distances between trees",
    "implemented": true
  },
  {
    "id": "retree",
    "category": "Interactive",
    "description": "Ladderize, strip lengths or outgroup-reroot",
    "implemented": true
  },
  {
    "id": "drawgram",
    "category": "Drawing",
    "description": "Rectangular SVG topology plotting",
    "implemented": true
  },
  {
    "id": "drawtree",
    "category": "Drawing",
    "description": "Radial SVG topology plotting",
    "implemented": true
  },
  {
    "id": "dnamove",
    "category": "Interactive",
    "description": "DNA topology scoring and NNI",
    "implemented": true
  }
];
  if (typeof module === "object" && module.exports) module.exports = programs;
  else root.PhyloPrograms = programs;
})(typeof globalThis !== "undefined" ? globalThis : this);
