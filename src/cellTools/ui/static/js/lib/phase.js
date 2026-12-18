// Phase names: a multiome phase is its branch prefix plus the modality phase (rna_qc = qc of the RNA branch).
export const kindOf = (p) => p.replace(/^(rna|atac)_/, '');
export const branchOf = (p) => { const m = /^(rna|atac)_/.exec(p); return m ? m[1] : /^(doublets|wnn|umap|cluster)$/.test(p) ? 'joint' : null; };
// A phase with an on/off switch (the doublet calls): its parameters carry `enabled`.
export const hasSwitch = (wf, p) => 'enabled' in (wf.parameters[p] || {});
// The QC phase of a branch (rna_umap -> rna_qc); the single-modality phases use plain names (qc).
export const qcPhase = (p) => { const m = /^(rna|atac)_/.exec(p); return m ? `${m[1]}_qc` : 'qc'; };
// The doublet phase that pairs with a phase's QC (rna_qc -> rna_doublets). Off or absent: false.
export const doubletsOn = (wf, p) => !!(wf.parameters[qcPhase(p).replace(/qc$/, 'doublets')] || {}).enabled;
