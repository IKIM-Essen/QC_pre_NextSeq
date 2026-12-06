# Synthetic CI references

The reference, protein, taxonomy and ONT FASTQ are synthetic test data. The
toy taxonomy contains one classified genus under Bacteria and the special
Viruses node that Kaiju expects. Test identifiers have no biological meaning.

To rebuild the 709-byte index with Kaiju 1.10.1 from this directory, run:

```sh
kaiju-mkbwt -l 0.001 -n 1 -a ACDEFGHIKLMNPQRSTVWY -o index proteins.faa
kaiju-mkfmi index
```

The ONT FASTQ contains the sequence in `reference.fa` with uniform quality
scores. Its read name is `synthetic-ont`.
