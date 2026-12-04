# RNA-seq Expression Quantification

**Tasnim Ansari | M.S. Bioinformatics & Computational Biology, University of Maryland**

Supplementary educational implementation of transcript abundance estimation, extending BIOI607 coursework concepts. Newly written portfolio code; not a recovered graded assignment.

## Scientific question

How can ambiguous fragments shared by multiple transcripts be allocated probabilistically, and how does effective transcript length influence normalized abundance?

## Methods

For transcript fragment fractions p, each compatibility class contributes a count-weighted log of the sum of compatible fractions to a simplified objective. EM alternates proportional allocation of ambiguous fragments and normalization of assigned counts. It stops when the maximum absolute change in fragment fraction falls below 1e-10 or the iteration limit is reached.

TPM is computed by dividing estimated fragment counts by effective lengths, then rescaling to a sum of one million. Fraction estimates are fragment fractions, not transcript molecule fractions.

## Analytical validation fixture

The example is synthetic: 60 fragments uniquely compatible with TX_A, 30 with TX_B, 90 shared by A and B, and 20 uniquely compatible with TX_C. Under the simplified model, the expected allocation is 120, 60 and 20 fragments respectively. The shared reads split 2:1 according to the unique evidence. Tests check this solution, conservation of counts, nondecreasing objective, TPM normalization, invalid input handling and non-identifiability. Completely ambiguous reads do not uniquely determine transcript proportions.

## Reproduce

Python 3.12; standard library only.

```bash
python -m unittest discover -s tests -v
python src/quantification.py --input examples/toy_equivalence_classes.json --out results
```

Outputs: abundance.tsv and convergence.json. Analytical expectations above are not observed execution results until the CI run is verified.

## Repository contents

- [EM and TPM implementation](src/quantification.py)
- [Synthetic example](examples/toy_equivalence_classes.json)
- [Unit tests](tests/test_quantification.py)
- [Salmon workflow template](docs/salmon_workflow.md)

## Limitations

The compatibility-class objective assumes uniform compatibility weights. It does not model alignment uncertainty, fragment-length distributions, sequence bias, GC bias, or the full read-generation process. It is not a reproduction of Salmon's inference algorithm. No real sequencing reads or Salmon execution results are included. The Salmon commands are a documented template requiring user-supplied inputs. TPM alone is not an appropriate count input for standard differential expression workflows.

[Academic portfolio](https://venusqueen.github.io/projects.html#academic-projects)
