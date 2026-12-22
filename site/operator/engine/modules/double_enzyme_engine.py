import csv

from modules.digestion_simulator import contextual_cuts, _build_subfragments
from modules.fragment_filter import filter_fragments


def build_pair_fragments(fragment, cuts, pair_name):
    start = int(fragment['start'])
    return _build_subfragments(fragment, [start + offset for offset in cuts], pair_name)


def run_double_enzyme_screening(
    fragments,
    enzyme_pairs,
    protocol,
    fasta,
    output_file,
    max_fragments=None,
    return_stats=False,
):
    """Digest fragments with each pair and stream valid pair fragments."""

    unique_enzymes = {}
    for enzyme1, enzyme2 in enzyme_pairs:
        unique_enzymes[enzyme1["enzyme_name"]] = enzyme1
        unique_enzymes[enzyme2["enzyme_name"]] = enzyme2

    pair_info = []
    for enzyme1, enzyme2 in enzyme_pairs:
        pair_info.append(
            (
                enzyme1["enzyme_name"] + "+" + enzyme2["enzyme_name"],
                enzyme1["enzyme_name"],
                enzyme2["enzyme_name"],
            )
        )

    total_input = 0
    total_valid = 0
    pair_stats = {
        pair_name: {
            "input_fragments": 0,
            "digested_fragments": 0,
            "generated_subfragments": 0,
            "generated_length": 0,
            "cut_events": 0,
            "valid_subfragments": 0,
        }
        for pair_name, _name1, _name2 in pair_info
    }
    reference_contigs = set(fasta.references)

    with open(output_file, "w", newline="") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=["enzyme", "chrom", "start", "end", "length"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()

        for fragment in fragments:
            total_input += 1
            if max_fragments is not None and total_input > max_fragments:
                break
            if fragment["chrom"] not in reference_contigs:
                continue

            chrom = fragment["chrom"]
            start = int(fragment["start"])
            end = int(fragment["end"])
            cuts_by_enzyme = {name: [x-start for x in contextual_cuts(fragment, enzyme["recognition_sequence"], fasta)]
                              for name, enzyme in unique_enzymes.items()}

            for pair_name, name1, name2 in pair_info:
                pair_stats[pair_name]["input_fragments"] += 1
                cuts = cuts_by_enzyme[name1] + cuts_by_enzyme[name2]
                if not cuts:
                    continue
                digested = build_pair_fragments(fragment, cuts, pair_name)
                pair_stats[pair_name]["digested_fragments"] += 1
                pair_stats[pair_name]["generated_subfragments"] += len(digested)
                pair_stats[pair_name]["generated_length"] += sum(
                    int(x["length"]) for x in digested
                )
                pair_stats[pair_name]["cut_events"] += max(len(digested) - 1, 0)
                valid = filter_fragments(digested, protocol)
                pair_stats[pair_name]["valid_subfragments"] += len(valid)
                for valid_fragment in valid:
                    writer.writerow(
                        {
                            "enzyme": pair_name,
                            "chrom": valid_fragment["chrom"],
                            "start": valid_fragment["start"],
                            "end": valid_fragment["end"],
                            "length": valid_fragment["length"],
                        }
                    )
                    total_valid += 1

            if total_input % 1000000 == 0:
                print(
                    "Processed cfDNA fragments:",
                    total_input,
                    "valid double fragments:",
                    total_valid,
                    flush=True,
                )

    if return_stats:
        return total_input, total_valid, pair_stats
    return total_input, total_valid
