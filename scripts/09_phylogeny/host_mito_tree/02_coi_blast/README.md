# COI barcode check of the odd Pyrobombus samples (2026-12-01)

Query: first 700 bp of the collaborator's COX1 CDS (`../00_from_collaborator/cds_alignments/COX1.nt.fasta`,
gaps removed), NCBI megablast vs `nt` restricted to `Bombus[Organism]`, HITLIST_SIZE 100
(web API; RIDs GYMAK759016, GYMAMCUW014, GYMAN7CP016, GYMARBFS016). Columns = standard BLAST tabular.

| sample | label in metadata | best hit (aln >= 550 bp) | identity |
|---|---|---|---|
| 202006191514 | huntii (Showalter Mtn UT) | *B. centralis* HQ929817 / KR898388 | 100.0 % |
| 202008071531 | flavifrons_flavifrons (Lockett Meadow AZ) | *B. centralis* HQ929817 | 99.7 % |
| 202006141434 | flavifrons_flavifrons (Moab UT), control | *B. flavifrons* JN293725 | 99.5 % |
| 202006260756 | vandykei (Reno NV), control | *B. vandykei* HQ553905 | 99.8 % |

Next-best species for the first two is *B. flavifrons* at 98.0-98.3 %, so the barcode separates them.
By patristic distance in the sample-level mitogenome tree, 202006140954 (huntii, Moab), 202006191500
(mixtus, Showalter Mtn) and 202008071558 (flavifrons_flavifrons, Lockett Meadow) are within 0.004 of
the two sequences above (vs 0.045 to the Moab/Truckee flavifrons), so the five samples form one
*B. centralis* lineage. None of the five contributes MAGs to snod_v5 or gilli_v3.
Metadata NOT yet changed (pending morphological re-check with the lab).

## NV048 (labelled robustus, re-identified atratus on 2026-11-30) — same check, 2026-12-01

RIDs GYMEH5R4014 (NV048), GYMF2JCR016 (NV032 = a true robustus, control).

| sample | label in metadata | best hit (aln >= 500 bp) | identity |
|---|---|---|---|
| NV048 | robustus → atratus | *B. atratus* MH221876 (Françoso et al.) | 100.0 %; *B. pauloensis* (= atratus) PQ835798 99.7 % |
| NV032 | robustus, control | *B. vagans* EU163120 / *B. griseocollis* BK063647 | 91.3 % (no *robustus* barcode in GenBank for this region) |

NV048 is *B. atratus* by COI barcode; NV032 shows a true robustus is ~9 % away from anything in GenBank,
so the NV048 match is not an artefact of the search. Note: the collaborator's per-gene files carry no
COX1/COX2/COX3/ATP6/ND2 for the Colombian atratus samples (only CYTB, ND1, ND4, ND5), so the atratus
placement in the mitogenome tree rests on those genes; NV048 itself has full COX1.
