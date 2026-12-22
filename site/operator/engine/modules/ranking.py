import csv


def normalize(values):
    if not values:
        return []
    maximum = max(values)
    if maximum == 0:
        return [0 for _ in values]
    return [value / maximum for value in values]


def merge_results(bs_file, cpg_file, roi_file, output):
    data = {}

    for path in [bs_file, cpg_file, roi_file]:
        with open(path) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                name = row["enzyme"]
                if name not in data:
                    data[name] = {}
                for key, value in row.items():
                    if key != "enzyme":
                        data[name][key] = float(value)

    names = list(data)
    bs = [data[name].get("BS", 0) for name in names]
    cpg = [data[name].get("TES_CpG", 0) for name in names]
    roi = [data[name].get("TES_ROI", 0) for name in names]

    bs_normalized = normalize(bs)
    cpg_normalized = normalize(cpg)
    roi_normalized = normalize(roi)

    rows = []
    epsilon = 0.01

    for index, name in enumerate(names):
        final_score = (
            (bs_normalized[index] + epsilon) ** 0.33
            * (cpg_normalized[index] + epsilon) ** 0.40
            * (roi_normalized[index] + epsilon) ** 0.27
        )
        rows.append([
            name,
            bs[index],
            cpg[index],
            roi[index],
            data[name].get("FU_BS", 0),
            data[name].get("FU_TES_CpG", 0),
            data[name].get("FU_TES_ROI", 0),
            final_score,
        ])

    rows.sort(key=lambda row: (-row[7], row[0]))

    with open(output, "w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "enzyme",
            "BS",
            "TES_CpG",
            "TES_ROI",
            "FU_BS",
            "FU_TES_CpG",
            "FU_TES_ROI",
            "FINAL_SCORE",
        ])
        writer.writerows(rows)
