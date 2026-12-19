# Sources and scope

The article cites Erdős's formulation of the problem of Erdős and Sauer and the link reduction by C. Davis and contributors. The earlier theorems used in the proof are listed in the [README](README.md).

The cyclic lower bound, Turán's graph theorem and complete Steiner quadruple systems are classical. The use of local sums of squares has precedents in flag algebras. We cite [A. A. Razborov's work on forbidden four-point configurations](https://people.cs.uchicago.edu/~razborov/files/turan.pdf). [Section 5 of the previous paper](https://github.com/Javilop/erdos-719-local-squares/blob/ae903cc0c1006bc786fc98ef393266d6b2e6dfc5/paper.pdf) gives the expansions used in these certificates.

The incidence counts and checking code adapt Javi Lopez's [twenty-one-point calculations](https://github.com/Javilop/erdos-719-local-squares/tree/ae903cc0c1006bc786fc98ef393266d6b2e6dfc5). That work uses the same MIT license for the original code and CC BY 4.0 for the text and data. We obtained the nineteen starting blocks on twenty-two points by searching for an exact cover of the triple orbits under the cyclic action fixing the last point. The existence of a system of this order is classical, as noted in Section 3.

HiGHS through SciPy was used to find multipliers for the inequalities. The proof checker needs only exact arithmetic and the Python standard library. The repository distributes no solver.
