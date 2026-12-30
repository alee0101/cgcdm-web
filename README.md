# CG-CDM Interactive Perturbation Web Portal (`github.io`)

**Live Demo:** https://alee0101.github.io/cgcdm-web/

A 100% client-side, zero-install web application for **CG-CDM (Chromatin-Gated, Confounder-Debiased Dynamical Model)**—hosted directly on **GitHub Pages** with zero backend server cost and complete data privacy.

## Features
- **Instant Multiome Perturbation Studio:** Explore pre-fitted real paired multiome models (**Mouse Heart E8.5–E16.5 VCMs** and **Human PBMC 10k Multiome**) with single KO, adjustable linear-space OE (2×–10×), and combinatorial multi-TF cocktails (`KO + KO`, `OE + OE`, `KO + OE`), live cis-ATAC chromatin-gate toggle, 2D PCA trajectory shift map, diverging top Up/Down DEG waterfall chart, and 1-click CSV export.
- **Bring Your Own Dataset (BYOD — 100% Local in Browser):** Drag-and-drop any single-cell `.csv`/`.tsv` expression matrix (or exported CG-CDM `.json` model bundle) to fit a confounder-debiased CG-CDM network directly inside the browser in 1–4 seconds—no data ever leaves the user's computer!

## Deploy to GitHub Pages in 3 Steps

1. Create a public GitHub repository (e.g., `cgcdm-web` or `<your-username>.github.io`).
2. Push the contents of `cgcdm_web/` to the `main` branch:
   ```bash
   cd cgcdm_web
   git init
   git add .
   git commit -m "Deploy CG-CDM interactive perturbation studio"
   git branch -M main
   git remote add origin https://github.com/<your-username>/cgcdm-web.git
   git push -u origin main
   ```
3. In your GitHub repo, go to **Settings → Pages → Build and deployment → Source: Deploy from a branch (`main` / `/ (root)`)** and click **Save**. Your live site will be online in ~60 seconds at `https://<your-username>.github.io/cgcdm-web/`!

## Test Locally
```bash
cd cgcdm_web
python3 -m http.server 8088
# Open http://localhost:8088
```
