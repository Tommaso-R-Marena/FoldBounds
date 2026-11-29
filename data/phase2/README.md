# Phase II validation data: what was and was not obtained

Retrieved 2026-11-29 from the sandbox. Nothing here is reconstructed from memory.

## Files
- `pfdb_tables_manavalan2019.csv` (29 rows). Machine-parsed from the PubMed Central open-access XML of
  Manavalan B, Kuwajima K, Lee J. "PFDB: A standardized protein folding database with temperature correction."
  Sci Rep 2019, doi:10.1038/s41598-018-36992-y, PMC6367381 (CC-BY 4.0), tables 2, 3 and 4.
  URL: https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=6367381&rettype=xml
  - Tab2 (12 proteins): the paper's list of two-state proteins used to estimate THf, beta_f. Tab3 (3 proteins):
    non-two-state proteins (2CRO, 1PGB, 1L63). Tab4 (14 rows, 10 distinct PDB IDs): ln kf test set; the table
    does not state the folding class.
  - IMPORTANT caveats: (i) these are only the subsets the paper used for temperature-correction fitting. The full PFDB
    (141 proteins: 89 two-state, 52 non-two-state, per the paper text) is hosted at http://lee.kias.re.kr/~bala/PFDB
    (HTTP 503 from this sandbox) and in a Sci Rep supplementary PDF (HTTP 403). It was NOT obtained.
    (ii) The `ref_marker_in_paper` column holds the paper's reference numbers that were fused to the PDB ID in the table
    cell; they are not data. (iii) PDB IDs are the paper's, with no chain or residue range; "L_pdb" is the
    residue count given in the paper. (iv) Columns not in a given table are blank. The two-state/non-two-state
    label is the paper's table assignment, not independently checked. (v) 1PGB (protein G B1, with 1PGA the
    structure used in our experiments) appears in the non-two-state list; verify against the primary source before use.
- No other tables are included.

## Not obtained (full text unavailable here)
- Plaxco-Simons-Baker 1998 JMB (PMID 9545386); Ivankov et al. 2003 Protein Sci (PMC2324001); Maxwell et al. 2005
  Protein Sci (PMC2279278); Garbuzynskiy 2013; Kamagata 2004 (PMID 15165862). PMC returns no body XML for the first
  three (publisher does not permit XML download; the PubMed MCP full-text tool returned an empty body for Maxwell 2005).
  Tables must be taken from the publisher PDFs.
- Cytochrome c foldon residue ranges (Maity 2005 PNAS; Hu 2016 PNAS; Krishna 2006/2007): PMC XML restricted/short.
  RNase H partially unfolded forms (Chamberlain, Handel, Marqusee 1996 NSB): only the abstract was visible; no residue ranges.
- Calorimetric kappa2 / dH_vH/dH_cal: no table visible. Privalov-Khechinashvili 1974, Makhatadze-Privalov 1995 and
  Kaya-Chan papers are not open in PMC. ProThermDB (https://web.iitm.ac.in/bioinfo2/prothermdb/) homepage is reachable, but its
  Downloads page exposed no direct file link, and it does not curate dH_vH separately.
- Start2Fold (https://start2fold.eu, 57 entries per the homepage dated 2026-11-29): the homepage is reachable. Every
  sub-path tried (/start2fold/ids, /proteins, /residues, /entry/*, template XML) returned the same ~10 kB shell page
  (the site itself says entry pages are failing due to hosting problems). Documented submission format: an XML template
  (static_tools/s2f/template...xml), but it could not be fetched. No data downloaded.
- RCSB (files.rcsb.org, www.rcsb.org) is reachable (HTTP 200), so PDB files can be fetched on demand.
