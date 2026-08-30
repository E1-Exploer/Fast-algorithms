# Third-party notices

NMF-Fast does not include the R NMF package source. It reimplements
NNDSVD (Boutsidis & Gallopoulos, 2008) as used by R NMF 0.28
`.nndsvd.internal`, with a randomized range finder in place of a
full LAPACK SVD.

- R NMF (GPL-2 / GPL-3), Gaujoux & Seoighe
- Boutsidis & Gallopoulos, Pattern Recognition 2008
- Halko, Martinsson & Tropp, SIAM Review 2011 (randomized SVD)
