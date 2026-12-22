import pysam
import csv


def count_cpg_in_sequence(seq):

    count=0

    seq=seq.upper()


    for i in range(len(seq)-1):

        if seq[i:i+2]=="CG":

            count+=1


    return count




def calculate_fragment_cpg(
        fragment_file,
        reference,
        output_file
):


    fasta=pysam.FastaFile(
        reference
    )


    results={}



    with open(fragment_file) as f:


        reader=csv.DictReader(
            f,
            delimiter="\t"
        )


        seen=set()


        for row in reader:


            key=(

                row["sample_id"],

                row["enzyme"],

                row["chrom"],

                row["start"],

                row["end"]

            )


            # 去除重复fragment

            if key in seen:

                continue


            seen.add(key)



            chrom=row["chrom"]

            start=int(row["start"])

            end=int(row["end"])



            seq=fasta.fetch(
                chrom,
                start,
                end
            )



            cpg=count_cpg_in_sequence(
                seq
            )


            enzyme=row["enzyme"]



            if enzyme not in results:


                results[enzyme]={

                    "unique_fragments":0,

                    "total_length":0,

                    "cpg_count":0

                }



            results[enzyme]["unique_fragments"]+=1


            results[enzyme]["total_length"]+=(
                end-start
            )


            results[enzyme]["cpg_count"]+=cpg



    with open(
        output_file,
        "w",
        newline=""
    ) as f:


        writer=csv.writer(
            f,
            delimiter="\t"
        )


        writer.writerow(

            [

            "enzyme",

            "unique_fragments",

            "total_length",

            "cpg_count",

            "cpg_density"

            ]

        )



        for enzyme,data in results.items():


            if data["total_length"]>0:


                density=(

                    data["cpg_count"]

                    /

                    data["total_length"]

                )


            else:

                density=0



            writer.writerow(

                [

                enzyme,

                data["unique_fragments"],

                data["total_length"],

                data["cpg_count"],

                density

                ]

            )
