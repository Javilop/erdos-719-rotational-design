# Residual degrees in tetrahedron packings

Javi Lopez · 19 December 2026

[Article](paper.pdf) · [Source](paper.tex) · [Exact counts](counts.txt) · [Certificates](data/) · [Verification workflow](.github/workflows/verify.yml)

Every family of $h$ triples on $22\le n\le 24$ points satisfies

$$h-3m\le T_n,$$

where $m$ is the maximum size of a packing of tetrahedra with no triple repeated, and $T_n$ is the largest size of a tetrahedron-free family. Using the unused triples as individual parts gives a partition into at most $T_n$ complete three-graphs. Together with [the preceding theorem](https://github.com/Javilop/erdos-719-local-squares/blob/ae903cc0c1006bc786fc98ef393266d6b2e6dfc5/paper.pdf) this proves the rank-three case of [Erdős Problem 719](https://www.erdosproblems.com/719) through order 24.

The main estimate applies to general families of four-sets. Randomly select the sets landing on blocks of a Steiner quadruple system. A surviving set can gain weight because it has lost neighbours. A transfer across shared triples gives a lower bound for the packing number in terms of just the four face degrees of each member. Sections 4 through 7 give the proof and its integer implementation.

The finite application uses the scoring identities from Sections 5 through 8 of the preceding article, a rotational quadruple system on 22 points, increment bounds through order 24 and 33 integer certificates.

## Reproduce the arithmetic

Use Python 3.11 or later with only its standard library. The checker uses integers and exact fractions. It requires neither an optimizer nor a computer algebra package.

```sh
python3 -B -O ci/check.py > reproduced.txt
diff -u counts.txt reproduced.txt
python3 -B -O ci/transfers.py
python3 -B -O ci/identities.py
python3 -B -O ci/negative.py
```

- [check.py](ci/check.py) verifies the increments and all 33 certificates. It checks signs and the allowed indices, recomputes all local minima and compares the integer totals with the published ones.
- [residual.py](ci/residual.py) constructs packing weights using integer arithmetic. [transfers.py](ci/transfers.py) checks the last inequalities with all eight combinations of possible degree drops and direct maximization over all nodes of every transfer function.
- [squares.py](ci/squares.py) enumerates 2,136 six-point classes, covers all $2^{20}$ labelled masks and evaluates the square contributions. Equation signs, overlap factors and conventions are given in [Section 5 of the previous article](https://github.com/Javilop/erdos-719-local-squares/blob/ae903cc0c1006bc786fc98ef393266d6b2e6dfc5/paper.pdf).
- [identities.py](ci/identities.py) checks the four designs, tests the counting identities on three families of triples per order, and directly expands the squares on four smaller examples.
- [negative.py](ci/negative.py) runs eighteen corruptions per certificate, including invalid signs and dimensions, altered totals and damaging square coefficients. Each case must fail at the expected check.

The [Actions workflow](.github/workflows/verify.yml) runs these checks and records the commit, the file digests and the numerical output. The proof combines the written arguments in the paper with exact finite computation. The examples and rejection tests are additional controls.

## Earlier results

- [The twenty-one-point theorem](https://github.com/Javilop/erdos-719-local-squares/blob/ae903cc0c1006bc786fc98ef393266d6b2e6dfc5/paper.pdf) supplies the starting order, the complement-link argument and the general score identities.
- [The nineteen-point theorem](https://github.com/Javilop/erdos-719-nineteen-vertices/blob/b9c26cf31c2e40dca69eea3b9721cdb42f305949/paper.pdf) supplies the smaller sampling systems. Section 3 of that paper proves the partial-design estimate for eighteen active points. Sections 4 through 6 give the earlier incidence counts.
- [The sampling lemma in the seventeen-point article](https://github.com/Javilop/erdos-719-seventeen-vertices/blob/ed187f2bf4c99ca72d9026d00aef84598599d596/paper.pdf) proves the weighted packing bound for a complete Steiner quadruple system.
- [Theorem 1 on deleting ten triples](https://github.com/Javilop/erdos-719-twenty-one/blob/dcefb839b33b163effcc9dcff3b4b9c95b03f050/paper.pdf) supplies a maximum packing whose deletion leaves a pair cover of the required size. We use this result only for links with packing number at most ten.

The cited papers have their own computational dependencies. The link argument builds on work by [C. Davis and contributors](https://github.com/1337isnot1337/solved-conjectures/blob/9a18b679ae4035ffba65a6470a998b47b4fe9e46/research/erdos-719-clique-decomposition/LINK-REDUCTION.md).

## Attribution and licensing

Javi Lopez used OpenAI Codex extensively in the research, proof development, coding, testing and writing. The paper, original exposition and data are [CC BY 4.0](LICENSE-DATA). The original verification code is [MIT](LICENSE). See the [source notes](THIRD-PARTY-NOTICES.md).
