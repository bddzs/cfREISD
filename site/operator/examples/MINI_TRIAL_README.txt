cfREISD mini trial v1

This demonstration uses two artificial input samples with 500 parent fragments each. It contains no patient records. Use the matching synthetic.fa reference. All 120 CpG targets and nine region intervals use that reference.

In the source distribution, see REPRODUCIBILITY.md and run verify_release.py --trial from the repository root after installing requirements.txt. The full-precision ranking is in example-ranking.tsv. MspI + HhaI ranks first with 5,090 retained products, 106 of 120 target CpG rows, three of three merged regions and a final score of 76.56. The file reference_geometry.tsv describes the constructed cut positions.

On the web server, select Load mini trial to run the registered example. The artificial inputs and reference belong together. This is a software check. It provides no estimate of experimental performance on real samples.
