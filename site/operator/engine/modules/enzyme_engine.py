from modules.digestion_simulator import simulate_digest
from modules.fragment_filter import filter_fragments
from modules.target_index import query_targets


def run_single_enzyme_screening(
    fragments,
    enzymes,
    protocol,
    fasta,
    target_index=None,
    max_fragments=None,
    record_callback=None,
    collect_records=True,
):
    """Screen enzymes while optionally streaming valid records to a sink.

    Existing callers keep the original return value.  Memory-safe callers set
    ``collect_records=False`` and provide ``record_callback``; valid fragment
    dictionaries are then written immediately instead of being retained.
    """

    stats = {}
    valid_fragment_records = []

    for enzyme in enzymes:
        stats[enzyme["enzyme_name"]] = {
            "input_fragments": 0,
            "digested_fragments": 0,
            "generated_subfragments": 0,

            "generated_length": 0,

            "cut_events": 0,
            "valid_subfragments": 0,
            "cpg_hits": 0,
            "roi_hits": 0,
        }

    from modules.contig_policy import CANONICAL_CONTIGS
    reference_contigs = set(CANONICAL_CONTIGS).intersection(fasta.references)

    for count, fragment in enumerate(fragments, start=1):
        if max_fragments is not None and count > max_fragments:
            break

        # Human cfDNA files may contain chrEBV or other auxiliary contigs that
        # are absent from the selected hg38 FASTA.  They are outside the human
        # scoring space and must not be sent to fasta.fetch().
        if fragment["chrom"] not in reference_contigs:
            continue

        for enzyme in enzymes:
            name = enzyme["enzyme_name"]
            stats[name]["input_fragments"] += 1

            subfragments = simulate_digest(fragment, enzyme, fasta)
            if not subfragments:
                continue

            stats[name]["digested_fragments"] += 1
            stats[name]["generated_subfragments"] += len(subfragments)
            stats[name]["generated_length"] += sum(
                int(x["length"]) for x in subfragments
            )
            stats[name]["cut_events"] += max(len(subfragments) - 1, 0)

            valid = filter_fragments(subfragments, protocol)
            stats[name]["valid_subfragments"] += len(valid)

            for valid_fragment in valid:
                record = {
                    "enzyme": name,
                    "chrom": valid_fragment["chrom"],
                    "start": valid_fragment["start"],
                    "end": valid_fragment["end"],
                    "length": valid_fragment["length"],
                }

                if record_callback is not None:
                    record_callback(record)

                if collect_records:
                    valid_fragment_records.append(record)

                if target_index:
                    for hit in query_targets(valid_fragment, target_index):
                        if hit["target_type"] == "CpG":
                            stats[name]["cpg_hits"] += 1
                        else:
                            stats[name]["roi_hits"] += 1

    return stats, valid_fragment_records
