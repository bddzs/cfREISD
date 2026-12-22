import csv


def load_targets(target_file):

    targets=[]

    with open(target_file) as f:

        reader=csv.DictReader(
            f,
            delimiter="\t"
        )


        for row in reader:

            targets.append(
                {

                "chrom":
                    row["chrom"],

                "start":
                    int(row["start"]),

                "end":
                    int(row["end"]),

                "target_id":
                    row["target_id"],

                "target_type":
                    row["target_type"]

                }
            )


    return targets



def overlap(
        fragment,
        target
):


    if fragment["chrom"] != target["chrom"]:

        return False



    if fragment["end"] <= target["start"]:

        return False



    if fragment["start"] >= target["end"]:

        return False



    return True



def count_targets(
        fragments,
        targets
):


    cpg_hits=set()

    roi_hits=set()



    for fragment in fragments:


        for target in targets:


            if overlap(
                fragment,
                target
            ):


                if target["target_type"]=="CpG":

                    cpg_hits.add(
                        target["target_id"]
                    )


                else:

                    roi_hits.add(
                        target["target_id"]
                    )



    return {

        "cpg_hits":
            len(cpg_hits),

        "roi_hits":
            len(roi_hits)

    }
