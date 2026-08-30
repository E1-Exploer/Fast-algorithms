# Push this tree to GitHub

Repository: https://github.com/E1-Exploer/CSOmap-Fast

This directory is the R package root (must contain `DESCRIPTION`).

```bash
cd CSOmap-Fast
git init   # skip if this folder is already a clone
git add .
git commit -m "CSOmapR 1.4.0 exact OpenMP + optional CUDA FP64"
git branch -M main
git remote add origin https://github.com/E1-Exploer/CSOmap-Fast.git
# if remote already exists:
# git remote set-url origin https://github.com/E1-Exploer/CSOmap-Fast.git
git push -u origin main
```

Windows PowerShell: same commands if `git` is on `PATH`.

Install after the push:

```r
devtools::install_github("E1-Exploer/CSOmap-Fast")
```
