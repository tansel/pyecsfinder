# PyECSFinder benchmark summary

Machines: gpubox1, mac. Subset: 54 hybrid blocks (6 per category). Labelled figures use the paper's rule (sense strand, at least 60% inside the insert) and are in-sample: the model was trained on these alignments, so they compare arms and do not measure accuracy.

## gpubox1

- Java vs --legacy: 330 vs 330 candidates, 0 only in Java, 0 only in the port, 0 call mismatches, largest relative feature difference 2.0e-16; equal: True.
- Positive control, Java vs the port with all fixes: equal: False (112 only in Java, 179 only in the port).

Seed spread, default pipeline, seeds [999, 1001, 1234] (sd is the sample standard deviation over 3 seeds):

| measure | mean | sd | min | max |
|---|---|---|---|---|
| scored | 406 | 4.5826 | 402 | 411 |
| tp_calls | 182 | 6.245 | 177 | 189 |
| true_tp_calls | 99.3333 | 5.1316 | 95 | 105 |
| precision | 0.5457 | 0.0155 | 0.5278 | 0.5556 |
| inserts_found | 33 | 2.0 | 31 | 35 |
| sense_precision | 0.8054 | 0.0022 | 0.8033 | 0.8077 |

TP-set Jaccard between seeds: 0.6712 to 0.7 over 3 pairs.


SISSIz unpatched vs patched (seed 1234):

| measure | unpatched | patched |
|---|---|---|
| scored | 411 | 411 |
| scored_antisense | 175 | 175 |
| tp_calls | 189 | 189 |
| sense_tp_calls | 130 | 130 |
| true_tp_calls | 105 | 105 |
| precision | 0.5556 | 0.5556 |
| sense_precision | 0.8077 | 0.8077 |
| inserts_found | 33 | 33 |
| sci_outside_training_range | 0 | 0 |
| TP Jaccard | 1.0 | |

Without vs with the seven fixes (patched SISSIz, seed 1234):

| measure | without_fixes | with_fixes |
|---|---|---|
| scored | 330 | 397 |
| scored_antisense | 100 | 167 |
| tp_calls | 145 | 166 |
| sense_tp_calls | 116 | 116 |
| true_tp_calls | 93 | 93 |
| precision | 0.6414 | 0.5602 |
| sense_precision | 0.8017 | 0.8017 |
| inserts_found | 31 | 31 |
| sci_outside_training_range | 0 | 0 |
| TP Jaccard | 0.6811 | |

Without vs with the pre-filter:

| measure | without | with |
|---|---|---|
| scored | 411 | 325 |
| scored_antisense | 175 | 141 |
| tp_calls | 189 | 151 |
| sense_tp_calls | 130 | 103 |
| true_tp_calls | 105 | 82 |
| precision | 0.5556 | 0.543 |
| sense_precision | 0.8077 | 0.7961 |
| inserts_found | 33 | 33 |
| sci_outside_training_range | 0 | 0 |
| TP Jaccard | 0.7989 | |
| windows | 1980 | 1463 |
| SISSIz seconds | 66757.741 | 41023.785 |

Speed and memory (same files, tools, SISSIz build and seed, run file by file with the same worker count; RSS is the largest single process, not the sum over workers): Java 3812.7 s, port 3667.9 s, median per-file ratio Java/port 1.077; peak RSS Java 394.5 MB, port 95.0 MB.

GPU SISSIz arm (build b6452d4, tansel-Alienware-Area-51-R5): identical to the CPU arm: True; wall 5599.8 s (CPU, 2026-10-23) against 155.5 s; SISSIz 66757.7 s against 1609.1 s.

Seed vote (TP in at least 3 of 5 runs, seeds [1234, 999, 1001, 1002, 1003, 2001, 2002, 2003, 2004, 2005]): two single runs share 0.659 to 0.735 of their TP calls (mean 0.7004, 45 pairs); the two votes from disjoint seed sets share 0.8377.

| calls | TP calls | true TP | precision | inserts found |
|---|---|---|---|---|
| vote_a | 176 | 95 | 0.5398 | 32 |
| vote_b | 175 | 97 | 0.5543 | 32 |
| single runs (mean) | 180.1 | 99.5 | 0.5523 | 32.8 |

| workers | wall s | speed-up |
|---|---|---|
| 1 | 423 | 1.0 |
| 2 | 218 | 1.9 |
| 4 | 117 | 3.6 |
| 8 | 74 | 5.7 |
| 12 | 71 | 5.9 |

## mac

- Java vs --legacy: 326 vs 326 candidates, 0 only in Java, 0 only in the port, 0 call mismatches, largest relative feature difference 2.0e-16; equal: True.
- Positive control, Java vs the port with all fixes: equal: False (111 only in Java, 182 only in the port).
- Java unseeded, two runs: scored Jaccard 0.8234, TP Jaccard 0.6351, identical features on 0 of 289 shared; identical runs: False.
- Java seeded, two runs: scored Jaccard 1.0, TP Jaccard 1.0, identical features on 326 of 326 shared; identical runs: True.
- Port, 12 vs 5 workers: scored Jaccard 1.0, TP Jaccard 1.0, identical features on 411 of 411 shared; identical runs: True.

Seed spread, default pipeline, seeds [999, 1001, 1234] (sd is the sample standard deviation over 3 seeds):

| measure | mean | sd | min | max |
|---|---|---|---|---|
| scored | 406 | 4.5826 | 402 | 411 |
| tp_calls | 182 | 6.245 | 177 | 189 |
| true_tp_calls | 99.3333 | 5.1316 | 95 | 105 |
| precision | 0.5457 | 0.0155 | 0.5278 | 0.5556 |
| inserts_found | 33 | 2.0 | 31 | 35 |
| sense_precision | 0.8054 | 0.0022 | 0.8033 | 0.8077 |

TP-set Jaccard between seeds: 0.6712 to 0.7 over 3 pairs.


SISSIz unpatched vs patched (seed 1234):

| measure | unpatched | patched |
|---|---|---|
| scored | 411 | 411 |
| scored_antisense | 175 | 175 |
| tp_calls | 224 | 189 |
| sense_tp_calls | 152 | 130 |
| true_tp_calls | 124 | 105 |
| precision | 0.5536 | 0.5556 |
| sense_precision | 0.8158 | 0.8077 |
| inserts_found | 38 | 33 |
| sci_outside_training_range | 190 | 0 |
| TP Jaccard | 0.8035 | |

Without vs with the seven fixes (patched SISSIz, seed 1234):

| measure | without_fixes | with_fixes |
|---|---|---|
| scored | 330 | 397 |
| scored_antisense | 100 | 167 |
| tp_calls | 145 | 166 |
| sense_tp_calls | 116 | 116 |
| true_tp_calls | 93 | 93 |
| precision | 0.6414 | 0.5602 |
| sense_precision | 0.8017 | 0.8017 |
| inserts_found | 31 | 31 |
| sci_outside_training_range | 0 | 0 |
| TP Jaccard | 0.6811 | |

Without vs with the pre-filter:

| measure | without | with |
|---|---|---|
| scored | 411 | 325 |
| scored_antisense | 175 | 141 |
| tp_calls | 189 | 151 |
| sense_tp_calls | 130 | 103 |
| true_tp_calls | 105 | 82 |
| precision | 0.5556 | 0.543 |
| sense_precision | 0.8077 | 0.7961 |
| inserts_found | 33 | 33 |
| sci_outside_training_range | 0 | 0 |
| TP Jaccard | 0.7989 | |
| windows | 1980 | 1463 |
| SISSIz seconds | 16510.342 | 10223.989 |

Speed and memory (same files, tools, SISSIz build and seed, run file by file with the same worker count; RSS is the largest single process, not the sum over workers): Java 1171.8 s, port 1123.6 s, median per-file ratio Java/port 1.109; peak RSS Java 303.3 MB, port 136.5 MB.

| workers | wall s | speed-up |
|---|---|---|
| 1 | 166 | 1.0 |
| 2 | 86 | 1.9 |
| 4 | 47 | 3.5 |
| 8 | 29 | 5.8 |
| 12 | 24 | 6.8 |

Resume: stopped after 696 s with 42 blocks done; resumed run exit 0; outputs identical to an uninterrupted run: True.

UCSC-format input:

- java_epo: exit 0, 11 scored, 10 TP, final.csv b34448d9affc
- java_ucsc: exit 1, 0 scored, 0 TP, final.csv 80f2d7ce3fbf
- port_legacy_ucsc: exit 0, 0 scored, 0 TP, final.csv 35aad84c9a14
- port_default_epo: exit 0, 12 scored, 6 TP, final.csv f947e86b948c
- port_default_ucsc: exit 0, 12 scored, 6 TP, final.csv f947e86b948c

## Classifier

Python forest against R on 4236 check rows: 0 mismatches; 0.72 ms per row.

