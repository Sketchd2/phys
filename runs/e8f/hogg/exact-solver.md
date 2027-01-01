# A more exact electron solver: the method in pseudo code (1 January 2027)

Asked for by the owner. **Pseudo code only: nothing of the solver is built.** Its rules for terms, signs and factors, and its one step, were checked by numbers
(`exact-solver-check.py`, section 5). Costs are reckoned, not measured.

## 1. What it does, for the owner

Electrons keep out of each other's way. Our best solver, CCSD(T), works out in full how they do so two at a time. Three at a time it only estimates, once, at the
end: that is the "(T)". Four at a time it leaves out. The new solver works out the threes in full, each answering to the others until nothing
changes, and then the fours.

What that changes we do not know, and we have had to guess it: a third of what the "(T)" itself gives. That guess is 8.6 K of water's error and 11.4 K of
ammonia's, and no amount of computing with today's programs makes it smaller. This solver would put a calculated number in its place, by the same laws and with nothing measured.

## 2. Which method

`o` is filled orbitals and `v` empty ones, the deepest electrons left out. Two waters have o = 8, two ammonias 8, two methanols 14, three waters 12.

| method | work | store | largest pair in 32 GB and a few hours on 12 processors | verdict |
|---|---|---|---|---|
| CCSD(T), what we have | o^3 v^4 once | o v^3 | far more than we need | leaves the guess |
| **CCSDT**: threes in full | o^3 v^5 a round | o^3 v^3 / 4 | o 8, v 100 to 160 (1 to 4 GB); o 12, v 60 | **first** |
| **CCSDTQ**: fours in full | o^4 v^6 a round | o^4 v^4 / 25 | o 8, v 38 (2.7 GB a copy); two methanols do not fit | **second** |
| CCSDT and fours once, "(Q)" | o^4 v^5 once | none for the fours, made in parts | o 14, v 50 or so | third, for methanol |
| selected configuration interaction | grows as the choice does | the choice | small molecules | no: it does not give two far molecules twice one, and our differences are 1e-6 of the whole |
| full configuration interaction | all ways to place them | the same | ten electrons in some ten orbitals | the judge in the tests |

**Recommended: one engine for any number at a time, run at 3 and then at 4.** The equations of CCSDTQ written by hand are some hundreds of terms, and that
is where such programs go wrong. A rule of twenty lines lists them instead, and one step works out each. The same engine at 2 must then give our CCSD, which
we have, and at 3 and 4 the exact answer wherever there are only so many electrons.

## 3. The pseudo code

### 3.1 What goes in

From `electrons::hf` and the density-fitted table that `electrons::coupled` uses: orbital coefficients, orbital energies `e`, and `B[Q,p,q]` over filled (`i j k l`) and
empty (`a b c d`) orbitals, `(pq|rs) = sum_Q B[Q,p,q] B[Q,r,s]`. `h[p,q]` is the one-electron part with the deepest electrons' field in it, and `E0` their energy and the nuclei's.

### 3.2 What is stored

An electron in orbital `p` with spin up or down is a *spin orbital*; all with spin up are numbered before all with spin down. A **string** is an ascending list of them.

    amplitudes of level m:  T[m][P, I]      P a string of m empty ones, I a string of m filled ones, as many up in P as in I
    for a closed shell       T[m][P, I] = T[m][P with spins turned, I with spins turned], so keep only blocks with (ups >= downs):
        m=2: up-up, up-down       m=3: 3 up, 2 up 1 down       m=4: 4 up, 3 up 1 down, 2 up 2 down
    place of a string in its block: its rank among ascending strings (a table of binomials), ups and downs apart
    a turned or re-ordered string is found with the sign of the re-ordering
    R[m] the same shape, what is left over ("residual")

Turning the spins of two sorted parts and putting the ups first again gives a sign, `(-1)^(ups*downs)` for each of P and I: with equal numbers in both, the two cancel.

| | T[3], one copy | T[4], one copy | work a round |
|---|---|---|---|
| o 8, v 38 | 0.1 GB | 2.7 GB | 1e13 |
| o 8, v 100 | 1.0 GB | | 1e13 |
| o 8, v 158 | 3.8 GB | | 8e13 |
| o 12, v 60 | 0.7 GB | | 4e12 |

Three copies are needed at the highest level (T, R, and the sum being made); what the extrapolation keeps goes to the disk.

### 3.3 The singles go into the integrals

    dress(t1):                                    # takes every term with a single out of the equations
        for X in h and each B[Q]:
            X[a, q] -= sum_i t1[a,i] X[i, q]      for every q          # rows of the empty ones first
            X[p, i] += sum_b X[p, b] t1[b,i]      for every p          # then columns of the filled ones
        f[p,q] = h[p,q] + sum_j ( 2 (pq|jj) - (pj|jq) )
        v[p,q,r,s] = (pr|qs) - (ps|qr)            over spin orbitals, each bracket 0 unless its two spins agree
        E = E0 + sum_i ( h[i,i] + f[i,i] )
    # afterwards X[a,i] is no longer X[i,a]. The parts of v with three or four empty indices are made from B as they are needed.

### 3.4 The list of terms, made by rule

The operator is `sum f[p,q] p+ q + 1/4 sum v[p,q,r,s] p+ q+ s r`. Of its creators, `nh` stand at filled orbitals, and of its annihilators `np` at
empty ones. Each of these must **meet** a line of an amplitude; the others are lines that go out.

    terms(k, n):        # all that reaches level k, amplitudes up to level n, singles already in the integrals
        for body in 1, 2;  nh in 0..body;  np in 0..body:
            for every ascending list  [(m, x, y), ..]  with 2 <= m <= n, x <= m, y <= m, x + y >= 1,  sum x = nh,  sum y = np:
                # x of an amplitude's filled lines and y of its empty ones are met
                if  sum m + body - nh - np == k:
                    give (body, nh, np, list, factor = product over equal entries of 1/(how many are equal)!)

That is 1, 4, 10 terms at levels 0, 1, 2 for n = 2; 1, 5, 13, 19 for n = 3; 1, 5, 14, 22, 34 for n = 4. They are made once and written out.

### 3.5 The one step

A **vertex** `W[P, I ; H, C]` has strings of outgoing empty (`P`) and filled (`I`) lines, and of lines still to be met, filled (`H`) and empty (`C`). It stands for
creators in the order `P H` and annihilators in the order `I C`, those written last to first. The operator itself is such a vertex: `W = v[P H, I C]` or `f[P H, I C]`.

    step(W, m, x, y):           # meets x filled and y empty lines of T[m]; gives a vertex with x and y fewer
        s0 = count_sign(|P|, |I|, |H|-x, |C|-y, x, y, m-y, m-x)
        for each H1 of x out of H, H2 the rest;  each C1 of y out of C, C2 the rest:
            for each string P1 of m-y empty and I1 of m-x filled ones, none of them in P or I and none of P1 in C1, I1 in H1:
                new[P+P1, I+I1 ; H2, C2] += s0 * sign(H1,H2) * sign(C1,C2) * sign(C1,P1) * sign(H1,I1) * sign(P,P1) * sign(I,I1)
                                            * W[P, I ; H, C] * T[m][C1+P1, H1+I1]
        # "+" joins two strings and sorts them; sign(A,B) is the sign of that sorting

    count_sign(p, i, h, c, x, y, p1, i1):      # of numbers of lines only, so a small table
        before = P(p) H1(x) H2(h), then the reverse of [I(i) C1(y) C2(c)],   then  C1'(y) P1(p1), then the reverse of [H1'(x) I1(i1)]
        after  = H1(1) H1'(1) .. H1(x) H1'(x),  C1(1) C1'(1) .. C1(y) C1'(y),  P P1 H2, then the reverse of [I I1 C2]
        return the sign of the permutation that takes `before` to `after`

The strings are ascending, so each way of meeting comes once, and no factor is left but the one of 3.4. No separate antisymmetrising is needed: joining strings does it.

**How it is made fast.** Inside one spin block the step is a product of matrices:

    for each batch of (P1, I1):                                   # as many as fill 200 MB; the batches are shared among the processors
        gather   A[(H1,C1), (P1,I1)] = signs * T[m][C1+P1, H1+I1]
        multiply G[(P,I,H2,C2), (P1,I1)] = W'[(P,I,H2,C2), (H1,C1)] * A      # W' is W with its signs, laid out once
        scatter  new[P+P1, I+I1 ; H2, C2] += signs * G             # leave out what would hold an orbital twice
    # Two processors must not add to one number: give each its own range of the smallest orbital of P+P1, and let it gather what it needs.
    # `product_nt` multiplies. On a card only "multiply" goes over, in single precision, one batch at a time; write it for the processor first.

### 3.6 One round: the residuals

    residuals(T, n):
        dress(T[1])
        for k in 1..n, for every term of terms(k, n):
            put its amplitudes in the order that costs least, the highest level last
            W = the operator's vertex;  for all but the last:  W = step(W, ..)         # remember each W by what made it: many terms share one
            add  factor * W  to  Sum[k, shape of W, last (m,x,y)]
        for each Sum:     R[k] += step(Sum, last)                                       # so T[4] is gone through a few times and not 34
        R[k] += the vertices that no amplitude meets: R[1] += f[a,i], R[2] += v[ab,ij]
        E += the one term of level 0:  the vertex v[ij,ab] met by T[2] with x = 2, y = 2
    # Only the kept spin blocks of R are made; sums over what is met run through all spins.
    # A vertex of v with four empty indices is never stored at large v: the step asks for it by rows, made from B.

Most of the time goes to three steps with T[n]: two empty lines met by two (v^2/2 or v^2 for each number), two filled ones (o^2), and one of each (o v for each pair of lines and spin).

### 3.7 To the answer

    solve(n):
        T = what is on the disk, or else singles and doubles from our CCSD (n=3), or all from n-1 (n=4); what is missing is 0
        repeat:
            E, R = residuals(T, n)
            for each level m:  T[m][P,I] -= R[m][P,I] / ( sum e[P] - sum e[I] )
                # the diagonal of the *undressed* f; all else of f stays in the terms. R is 0 at the answer, whatever divides it.
            extrapolate by the last 6 rounds (`diis_weights`), the errors being the steps of levels 1 and 2 only; the same weights for the higher levels, read from the disk in pieces
            write T and the round's number to a new file, then rename it over the old
            settled when |E - E before| < 1e-8 hartree and the largest step < 1e-6, twice running
        return E

**After a stop** it begins at the last whole round. A round of more than half an hour also writes `R` and the list of finished Sums after each Sum. A run that
has not settled in 40 rounds says so and gives no number. 1e-8 hartree is far below what matters: 1 K is 4e-5 hartree a molecule, and the far pairs come twenty to a molecule.

### 3.8 The fours once, for what does not fit

    once():             # after solve(3)
        for each batch of strings (P, I) of level 4:            # never more than one batch held
            t4[P,I] = - sum of the terms of level 4 that hold no T[4]  /  ( sum e[P] - sum e[I] )
            r2, r3 += what t4 puts into the terms of levels 2 and 3 that hold T[4]
        return  sum T[2] * r2 + sum T[3] * r3        over strings, the T[2] and T[3] of solve(3)

This takes the amplitudes themselves for the multipliers that an exact derivative would use. It is the thought behind the published CCSDT(Q); whether it is that
formula term by term I have not checked, and this part was **not** tested by numbers. It is to be believed only after it has come near CCSDTQ on the pairs where both can be run.

## 4. How it would be used here

Never by itself: only as what it adds to CCSD(T), which a smaller set of orbitals gives well enough.

    for a group g (a pair, or three), in all the group's functions, its molecules alone in the same functions:
        D3(g) = [CCSDT - CCSD(T)](g) - sum over its molecules       functions `top2`, empty orbitals trimmed (`coupled::trimmed`) to some 100
        D4(g) = [CCSDTQ - CCSDT](g)  - sum over its molecules       a small whole set, some 24 functions a molecule, v = 38
        for threes, less their pairs as well; D3 only, v = 60

- **Groups:** from those stage 1 drew: pairs p0, p1 four each, p2 and p3 two each, threes t0 and t2 two each; for water and ammonia. Listed and pushed before they are run.
- **Trimming:** stage 1 found that an orbital at the edge may be kept in the pair and dropped in the molecule. So D3 is run again with three times as many kept on two pairs, and for D4 nothing is trimmed.
- **Into the count:** both hang closely on what "(T)" gives the same group, which stage 1 has for many more. So take one ratio a sort, `q = sum D / sum (T)` for the pairs and for the threes, and add
  `m_k * q * mean (T)_k` for each kind `k` to the reference, `m_k` being how many of the kind a molecule has. The row "past CCSD(T), a guess" becomes the scatter about `q`, with the two checks (more orbitals; a larger set for D4 on one pair) added.
- This rule goes into `stage1/RULE.md` before the first number is seen. Nothing measured enters anywhere.

## 5. How each step is proved before it is believed

**Already checked** (`exact-solver-check.py`, four electrons, eight spin orbitals, numbers by chance, against the whole space by brute force): the list of 3.4 with its factors, for n = 2, 3, 4 at every level; the dressing
of 3.3; and the step of 3.5 with its signs. The largest disagreement is 2e-15 where the numbers are about 1. With one sign left out it is wrong by 4. Spin blocks, 3.6's sharing, 3.7 and 3.8 are not covered.

In the order of writing, each also shown to fail on a planted fault:

1. **A judge**: full configuration interaction over strings for some ten electrons in ten orbitals, its operator made by Slater's and Condon's rules, sharing no code with the engine. Two electrons: it equals our CCSD.
2. **The engine, slow and plain**, with the same small operator: n = 2 equals `coupled`'s CCSD to 1e-9 hartree for water and for two waters.
3. **Two electrons** (hydrogen): every n gives CCSD's number, and T[3] and T[4] have no strings at all.
4. **Four electrons** (two hydrogens near each other, lithium hydride): n = 4 equals the judge to 1e-9. n = 3 does not, and is nearer than n = 2.
5. **Three at a time by itself:** the judge's space with `e^-T H e^T` worked out in it gives CCSDT and CCSDTQ for any small molecule (slow, a page of code). Water in its own orbitals, ten electrons: n = 3 and 4 equal it.
6. **Two far molecules are twice one**, at n = 3 and 4, to 1e-8: what the differences of section 4 stand on.
7. **The fast step equals the plain one** on every term, number by number; one processor equals twelve; a run stopped and gone on with equals one that was not.
8. **3.8** against CCSDTQ on the pairs of section 4.

## 6. What it takes, and what it leaves

| | |
|---|---|
| writing and proving, by a session | one to two days, most of it waiting for tests. Earlier I said one or two weeks; that was before the terms came from a rule |
| D3 of a pair, o 8, v 100 | some 2 hours on the PC |
| D4 of a pair, o 8, v 38 | some 3 hours on the PC |
| all of section 4, both substances, checks with it | some 150 hours on the PC: 6 days |
| methanol afterwards | D3, and D4 by 3.8 only: two of them have o = 14, which CCSDTQ in full does not fit |

Hours are from 15 rounds, 5e10 operations a second and three times that for gathering and scattering: a guess until the plain engine runs.

**The error:** the fifth row would go from 8.6 and 11.4 K to perhaps 2 K each (reckoned; how closely D follows "(T)" is not known). With all the other rows
brought down as `blind-match.md` lists them, water and ammonia would then stand at some 4 to 5 K, not yet 3: what is left is mostly the functions in the coupled clusters. By itself, with nothing else
done, it takes water from 17 K to 14 and ammonia from 19 to 15, so **rows 3 and 4 of that table (75 hours, no new program) are still the better first step**.

## Where it comes from

The equations are the published ones, put here in my own words **from memory; no paper was opened for it, and no one's program**. To be looked up before it is written:
the cluster equations by diagrams, Kucharski and Bartlett (Adv. Quantum Chem. 18, 1986) and CCSDTQ (J. Chem. Phys. 97, 1992); CCSDT, Noga and Bartlett (J. Chem. Phys. 86, 1987); any level by strings, Kallay and
Surjan (J. Chem. Phys. 115, 2001), and by determinants, Hirata and Bartlett and Olsen (both 2000); singles in the integrals, Koch and others (1994); CCSDT(Q), Bomble, Stanton, Kallay and Gauss (J. Chem. Phys. 123, 2005).
