# Verification record for version 1.0.0

## What supports each conclusion

| Claim | General argument | Finite or independent checks |
| --- | --- | --- |
| Degree classification | Section 3 proves the completion criterion, the period constraint and the three constructions. | A separate derivation of the criterion and classification was compared against the proof. The software gives explicit decoders in three degrees and tests every normalized tuple with nonzero coordinates in two excluded examples. |
| Sextic cost | Section 4 proves the lower bound, the conditions for equality, the obstruction at seven and the existence argument for all larger split fields. | A separate mathematical check covered necessity and sufficiency. The two public programs test the obstruction and directly evaluate the coefficients of the explicit formulae at orders 7, 13 and 25. |
| Cubic example | Section 5 gives the missing-axis conditions and counts supports and deletions. | A separate enumeration checked 144 supports and 216 labelled deletions. The public generator uses elimination. The replay uses the three missing-axis conditions and checks each matrix witness. |

The separate derivations and comparisons used AI workers. For each comparison, an initial answer to a scoped problem was recorded before the comparison with the proposed solution. Shared problem statements and possible shared model families limit independence. The general proofs were checked as mathematics in prose. Some component identities were also explored in a proof assistant. No formal verification of these theorems or human peer review is claimed.

The two programs here were prepared together for reproducibility. They use different methods within the same software package. Replaying the public files is a further consistency check. It does not provide another independently staffed review.

## How to read the generated JSON

Run the [README commands](README.md) from the top level. All indices start at zero. A field element in a prime field is its least nonnegative residue. In the fields of orders 4 and 25, the integer $a+p b$ denotes $a+bw$ with $0\leq a,b<p$. For $p=2$ use $w^2=w+1$. For $p=5$ use $w^2=2$.

The basis is $1,u,\ldots,u^{n-1}$ with $u^n=d$. Each form lists its values on the basis in that order. Weights list the coordinates of the output in the same basis. If a measurement row is scaled, its weight must be divided by the square of the scale.

- In `degree.json`, each example has field order `q`, extension degree `degree`, radicand `d`, and parallel lists `forms` and `weights`. The exclusions count tuples with first coordinate one and every coordinate nonzero. Lemma 1 rules out zero coordinates. Projective rescaling then sets the first coordinate to one.
- In `sextic.json`, the obstruction table lists the two ratios for each fixed pair $(A,C)$ in order of the listed values of $B$. A null first ratio means $R_1=0$. The examples use $y=z=1$ and the stored $h,\beta,\gamma$. Over the field of order seven there is an additional fixed point.
- In `cubic.json`, each support contains a full orbit and a sorted list of axis indices. The point order for the weights is the orbit followed by these axes. For an infeasible support the nine entries of `separator` are ordered by $3i+j$. They annihilate every measurement column but leave at least one target column nonzero.
- A deletion record identifies the orbit by its first normalized row. Bit $i$ of `mask` indicates that axis $i$ is present before the deletion. For each loss, let $i$ be the deleted index and let $j<k$ be the other indices. Row $(i,i)$ of the reduced measurement matrix equals `factor` times row $(j,k)$. The two target rows fail the same equality. The summary array is ordered yes-to-yes, yes-to-no, no-to-yes, no-to-no.

## Methods and limitations

`field.py` uses finite tables. `reproduce.py` builds measurement matrices and reduces the augmented matrix containing the target and an identity matrix. It substitutes each proposed decoder or separating functional back into the original equations. It also evaluates the explicit sextic formula.

`replay.py` reads the saved witnesses. It uses polynomial convolution in the base field, iterates multiplication by the basis generator to find conjugates, and checks each coefficient. For the square table it computes diagonal residuals directly for all 216 nonzero triples $(y,z,h)$ over the field of order seven. It checks that the ratios depend only on the twelve triples $(A,B,C)$. The cubic replay generates projective points by the position of the leading one, tests the omitted-axis equalities, checks all certificates and accounts for every labelled deletion.

The [tests](test_reproduce.py) cover rescaling, reducible input, incomplete and duplicate orbits, incorrect costs, altered weights, lost records, incorrect separators and wrong deletion factors. All checks are active under optimized Python. The hash inventory in [PROVENANCE.json](PROVENANCE.json) distinguishes the source and PDF from the output of the finite computations.

## Attribution

Codex assisted in derivation, implementation, comparison and writing. Claude assisted with assessing the scope. Gemini suggested literature comparisons. The published claims rely on the proof in the paper and the cited sources. The degree-two construction has a direct precedent in Randriambololona and Rousseau. The fixed-support linear span test is classical. The literature comparison covers the sources discussed in the paper and is not a claim of priority.
