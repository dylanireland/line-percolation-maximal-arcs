# Line percolation and maximal arcs in finite projective planes

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10737](https://hexagonmath.org/2612.10737).

In a finite projective plane an infection spreads along lines: as soon as r points of a line are infected, the
whole line is. How many points can be infected at the beginning without the whole plane falling ill? In 2016 D.
Gerbner, B. Keszegh, G. Mészáros, B. Patkós and M. Vizer conjectured a formula for all large r [1]. The paper in
this repository, [paper.tex](paper.tex), shows exactly when the formula is right, and that it is often wrong.

## The plane and the rule

A projective plane of order q has q^2 + q + 1 points and as many lines. Every line has q + 1 points, and every
two lines have exactly one common point. The smallest one, with q = 2, has seven points. Here they are called 0 to
6, and the lines are

    013  124  235  346  450  561  602

Take r = 2. If 0, 1 and 2 are infected, then the lines 013, 124 and 602 have two infected points each, so 3, 4 and
6 become infected, and after that 5. If 0, 1 and 3 are infected, nothing happens: these three points are a line,
and every other line has only one of them. Every set of four points infects everything. So the answer for q = 2
and r = 2 is 3.

## The question and the answer

Let M be the largest number of points that can be infected without the whole plane falling ill. The authors of
[1] proved that M is at most (q+1)(r-1), and conjectured that M is equal to this number whenever r is at least
q/2 + 2.

The paper shows: M = (q+1)(r-1) if and only if the plane has a maximal arc of degree n = q + 2 - r. This is a set
of points that is not empty and has either no point or exactly n points on every line. The points outside such a
set are the largest harmless sets.

It is easy to see that a maximal arc of degree n can only exist if n divides q. So the conjecture is wrong for
r = q in every plane of odd order q from 5 on. For the planes over finite fields one can say more, because their
maximal arcs are known [2, 3]: if q is odd, the conjecture is true only for r = q + 1, and if q is a power of 2, it
is true exactly if q + 2 - r is a power of 2, too.

The planes of order up to 8, with the values of r that the conjecture is about (without r = q + 1, where it is
always true):

| q | r | conjectured | true value of M |
| --- | --- | --- | --- |
| 4 | 4 | 15 | 15 |
| 5 | 5 | 24 | 21 |
| 7 | 6 | 40 | 36 |
| 7 | 7 | 48 | 45 |
| 8 | 6 | 45 | 45 |
| 8 | 7 | 54 | 51 |
| 8 | 8 | 63 | 63 |

## The idea of the proof

Look at the healthy points instead of the infected ones. An infected set does not spread any further exactly if
every line has either no healthy point or at least n of them. In this case each of the q + 1 lines through a healthy
point has at least n - 1 other healthy points, and this gives the bound (q+1)(r-1) for the number of the
infected ones. If the bound is reached, every line with a healthy point has exactly n of them.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about ten seconds. The last line has to be
CONFIRMED. The program knows only the plane and the rule. It goes through all sets of points for q = 2 and 3,
through all sets of the critical sizes for q = 4, and finds the numbers 21 and 45 for r = q = 5 and r = q = 7 by a
complete search. For every row of the table it checks a harmless set with that many points. These sets are in
[sets.json](sets.json), each given by its healthy points.

    python3 second_check.py

This takes about ten seconds as well. It shares no code with the first program, builds the planes in another way,
and repeats the arithmetic of the proof for the table.

That the statements hold for every plane rests on the proofs in the paper, which do not use the programs.

## What was known, and what is open

- The process on grids is due to P. Balister, B. Bollobás, J. Lee and B. Narayanan. The bounds
  q(r-1) + 1 and (q+1)(r-1) for M, the exact value for r < q/2 + 2 and two cases of equality, which come from
  hyperovals, are in [1].
- Maximal arcs have been studied since the 1950s. R. H. F. Denniston constructed them for all powers of 2 [2], and
  S. Ball, A. Blokhuis and F. Mazzocca proved that the planes over finite fields of odd order have none except the
  trivial ones [3].
- For r = q the healthy points form a set without tangents: no line has exactly one of them. The smallest sets of
  this kind were studied by A. Blokhuis, Á. Seress and H. Wilbrink, see [4, 5]. Their bound shows that for odd q the
  conjectured value is too large by at least the square root of 2q, divided by 4.
  In the language of codes N. Kashyap and A. Vardy proved in 2003 that in every plane of odd order q such a set has at
  least q + 3 points, and at least q + 5 if 3 does not divide q [6]. They do not speak about percolation, but
  together with the remark above on healthy points this already shows that the conjecture is wrong for r = q if q is
  odd and at least 5.
- The value of M is not known in general if there is no maximal arc.

How the work was made is stated in the Acknowledgments of the paper.

1. D. Gerbner, B. Keszegh, G. Mészáros, B. Patkós and M. Vizer, [Line percolation in finite projective
   planes](https://arxiv.org/abs/1608.00531), *SIAM Journal on Discrete Mathematics* 32 (2018), 864-881,
   Conjecture 16 of the arXiv version. The text of the journal version was not available.
2. R. H. F. Denniston, [Some maximal arcs in finite projective
   planes](https://doi.org/10.1016/S0021-9800(69)80095-5), *Journal of Combinatorial Theory* 6 (1969), 317-319.
3. S. Ball, A. Blokhuis and F. Mazzocca, [Maximal arcs in Desarguesian planes of odd order do not
   exist](https://doi.org/10.1007/BF01196129), *Combinatorica* 17 (1997), 31-41.
4. G. Van de Voorde, [On sets without tangents and exterior sets of a conic](https://arxiv.org/abs/1201.0484),
   *Discrete Mathematics* 311 (2011), 2253-2258.
5. T. Héger and Z. L. Nagy, [Avoiding secants of given size in finite projective
   planes](https://arxiv.org/abs/2409.14213), *Journal of Combinatorial Designs* 33 (2025), 83-93.
6. N. Kashyap and A. Vardy, [Stopping sets in codes from designs](https://ece.iisc.ac.in/~nkashyap/Papers/stopsets.pdf),
   *IEEE International Symposium on Information Theory* 2003, p. 122 (the link leads to the full version).

The paper has the full list of references.

## License and citation

Programs and data: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
