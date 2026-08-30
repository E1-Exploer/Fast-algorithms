# Push this tree to GitHub

Repository: https://github.com/E1-Exploer/NicheNet-Fast

This directory is the R package root (must contain `DESCRIPTION`).

```bash
cd NicheNet-Fast
git init   # skip if this folder is already a clone
git add .
git commit -m "nichenetfast 0.1.0 exact CPU/GPU ligand activity + batched PPR"
git branch -M main
git remote add origin https://github.com/E1-Exploer/NicheNet-Fast.git
# if remote already exists:
# git remote set-url origin https://github.com/E1-Exploer/NicheNet-Fast.git
git push -u origin main
```

Create the empty repo on GitHub first (no README), then push.
Windows PowerShell: same commands if `git` is on `PATH`.

Install after the push:

```r
devtools::install_github("E1-Exploer/NicheNet-Fast")
```
