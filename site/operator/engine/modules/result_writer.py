import os
import csv



def write_enzyme_results(
        stats,
        sample_id,
        output_file
):


    os.makedirs(
        os.path.dirname(output_file),
        exist_ok=True
    )


    new_file=not os.path.exists(
        output_file
    )


    with open(
        output_file,
        "a",
        newline=""
    ) as f:


        writer=csv.writer(
            f,
            delimiter="\t"
        )


        if new_file:


            writer.writerow(
            [

            "sample_id",

            "enzyme",

            "input_fragments",

            "digested_fragments",

            "generated_subfragments",

            "valid_subfragments",

            "fragment_utilization",

            "cpg_hits",

            "roi_hits"

            ]
            )



        for enzyme,data in stats.items():


            generated=data[
                "generated_subfragments"
            ]


            if generated>0:

                utilization=(
                    data["valid_subfragments"]
                    /
                    generated
                )

            else:

                utilization=0



            writer.writerow(
            [

            sample_id,

            enzyme,

            data["input_fragments"],

            data["digested_fragments"],

            generated,

            data["valid_subfragments"],

            utilization,

            data["cpg_hits"],

            data["roi_hits"]

            ]
            )
