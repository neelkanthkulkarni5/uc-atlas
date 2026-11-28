# UC Multiomics Atlas

Interactive atlas of epithelial transporter and barrier gene expression in ulcerative colitis (UC),
linked to the stool metabolome. Eight genes — DRA (SLC26A3), PAT1 (SLC26A6), MDR1 (ABCB1),
NHE3 (SLC9A3), CFTR, MUC2, ASBT (SLC10A2), SERT (SLC6A4) — across seven public cohorts.

**Live app:** https://neelkanthkulkarni5-uc-atlas-app-sjcp8j.streamlit.app/

**Run locally**
```bash
pip install -r requirements.txt
streamlit run app.py        # if app.py sits at the top of the folder
streamlit run app/app.py    # if it sits in an app/ subfolder
```

**Data sources** (all public; this repository contains only processed, derived tables)
- GSE75214 — Vancamelbeke M, et al. Inflamm Bowel Dis. 2017;23(10):1718-29.
- GSE87466 — Li K, et al. J Pediatr Gastroenterol Nutr. 2018;67(1):45-52.
- GSE38713 — Planell N, et al. Gut. 2013;62(7):967-76.
- GSE9452 — Olsen J, et al. Inflamm Bowel Dis. 2009;15(7):1032-8.
- GSE13367 — Bjerrum JT, et al. Inflamm Bowel Dis. 2010;16(6):999-1007.
- GSE11223 — Noble CL, et al. Gut. 2008;57(10):1398-405.
- iHMP/HMP2 (ibdmdb.org) — Lloyd-Price J, et al. Nature. 2019;569(7758):655-62.

HMP2 transporter analyses use colonic biopsies only, summarised per participant; stool metabolites
are summarised per participant. Results are from a manuscript in preparation and may change.
