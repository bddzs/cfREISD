import csv
import math

import pysam


def calculate_bs(valid_fragment_file, reference, output_file):
    """Calculate BS in one streaming pass over valid fragments."""

    fasta = pysam.FastaFile(reference)
    enzyme = {}
    total_cpg = 0
    total_length = 0
    total_fragments = 0

    try:
        with open(valid_fragment_file) as handle:
            reader = csv.DictReader(handle, delimiter="\t")

            for row in reader:
                sequence = fasta.fetch(
                    row["chrom"],
                    int(row["start"]),
                    int(row["end"]),
                ).upper()

                length = len(sequence)
                cpg = sequence.count("CG")
                name = row["enzyme"]

                total_fragments += 1
                total_length += length
                total_cpg += cpg

                if name not in enzyme:
                    enzyme[name] = {
                        "length": 0,
                        "cpg": 0,
                        "fragment": 0,
                        "cpg_positive": 0,
                    }

                data = enzyme[name]
                data["length"] += length
                data["cpg"] += cpg
                data["fragment"] += 1
                if cpg > 0:
                    data["cpg_positive"] += 1
    finally:
        fasta.close()

    background_density = (
        total_cpg / total_length
        if total_length > 0
        else 0
    )

    with open(output_file, "w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "enzyme",
            "BS_efficiency",
            "BS_rate",
            "BS",
            "FU_BS",
        ])

        for name, data in enzyme.items():
            density = (
                data["cpg"] / data["length"]
                if data["length"] > 0
                else 0
            )
            efficiency = (
                density / background_density
                if background_density > 0
                else 0
            )
            rate = (
                data["cpg_positive"] / data["fragment"]
                if data["fragment"] > 0
                else 0
            )
            bs = math.sqrt(efficiency * rate)
            utilization = (
                data["fragment"] / total_fragments
                if total_fragments > 0
                else 0
            )

            writer.writerow([
                name,
                efficiency,
                rate,
                bs,
                utilization,
            ])
