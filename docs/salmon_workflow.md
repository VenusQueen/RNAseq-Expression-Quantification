# Salmon workflow (command template, not executed)

Use a matched reference transcriptome, paired FASTQ files, and a recorded Salmon version. Verify the library type and reference provenance. Decoy-aware indexes are recommended for real analyses; follow the official documentation for constructing the gentrome and decoy list. The following minimal transcript-only example is illustrative.

```bash
salmon --version
salmon index -t transcripts.fa -i salmon_index
salmon quant -i salmon_index -l A -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz --validateMappings --seqBias --gcBias -p 8 -o sample_quant
```

Inspect quant.sf (Name, Length, EffectiveLength, TPM, NumReads) and auxiliary mapping/library diagnostics. TPM measures relative abundance within a sample; it is not a substitute for count-based differential expression modeling. Record software version, reference release, parameters, library type and QC. The educational EM code uses a simplified compatibility likelihood and does not implement Salmon's mapping, bias correction, fragment-length model, or inference machinery.

Reference: Patro et al. (2017), Salmon provides fast and bias-aware quantification of transcript expression, Nature Methods 14, 417–419. https://doi.org/10.1038/nmeth.4197

Documentation: https://salmon.readthedocs.io/
