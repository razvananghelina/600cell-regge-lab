# Preserved symbolic-comparison failure and frozen correction

Date: 2026-09-06.

The first geometric adversary, source `d133ed4`, returned **15/17 OPEN**.
Its complete artifact was committed at `9eabf96` before diagnosis. All
numerical action/derivative checks passed at 90 and 140 digits; two exact
checks failed. This is not recorded as an accepted result.

The diagnostic then printed the operands and their exact differences:

```text
3*(L0-L1)^2/4 versus 3*(L1-L0)^2/4: structural equality false,
expanded difference zero.

-8*(2*t^2-1) versus 8-16*t^2: structural equality false,
expanded difference zero.
```

SymPy `==` tests expression structure, not general algebraic equivalence.
Both failed assertions used structural equality on differently factored
polynomials. The physical expressions, causal inequalities and independent
geometry are unchanged.

Before rerunning, freeze this narrow correction:

1. test each of the two polynomial differences by exact expansion to zero;
2. add one hostile check: changing either expected polynomial by +1 must
   remain nonzero under the same comparison procedure;
3. retain all equations, domains, controls, precision, numerical tolerances,
   primary hash and acceptance ceilings;
4. retain the first artifact at `9eabf96` in immutable Git history.

An 18/18 corrected result would corroborate the dictionary, not create an
independently selected matter action or a physical cosmology.
