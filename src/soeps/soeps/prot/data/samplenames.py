import re

import pandas as pd


# 2022 samples
BATCH1_RE = re.compile(
    r"^(?P<sample_id>\d\d)"
    r"_(?P<donor_id>\d{2}\-\d{4})"
    r"_(?P<crosslink_status>nCL|CL)"
    r"_(?P<treatment_status>NA|3HCD3CD28)"
    r"(?P<is_fullproteome>|_fullproteome)"
    r"(?P<is_rerun>|_rerun)$"
)

# 2023 samples (on DDA)
BATCH2_RE = re.compile(
    # 15_D1_nCL_Torin_3HCD3CD28_totalproteome
    r"^(?P<sample_id>\d\d)"
    r"_(?P<donor_id>D\d+)"
    r"_(?P<crosslink_status>nCL|CL)"
    r"_(?P<treatment_status>DMSO|Torin|DMSO_3HCD3CD28|Torin_3HCD3CD28)"
    r"(?P<is_fullproteome>|_totalproteome)"
    r"(?P<is_rerun>|_rerun)$"
)

# 2023 samples (on DIA)
BATCH3_RE = re.compile(
    # 597_4-14-2023_1_S1-C1_09_D1_nCL_DMSO_totalproteome
    r"^(?P<supplier_id>\d+_\d+\-\d+\-\d+_\d+_S1\-[ABCD]\d+)"
    r"_(?P<sample_id>\d\d)"
    r"_(?P<donor_id>D\d+)"
    r"_(?P<crosslink_status>nCL|CL)"
    r"_(?P<treatment_status>DMSO|Torin|DMSO_3HCD3CD28|Torin_3HCD3CD28)"
    r"(?P<is_fullproteome>|_totalproteome)"
    r"(?P<is_rerun>|_rerun)$"
)


def get_sample_table(sample_names):
    sample_table = pd.DataFrame.from_dict({
        s: next(
            (m.groupdict() | {"batch": batchname})
            for (batchname, m) in (
                (batchname, r.match(s))
                for (batchname, r) in zip(["batch_2022_DDA", "batch_2023_DDA", "batch_2023_DIA"], [BATCH1_RE, BATCH2_RE, BATCH3_RE])
            )
            if m is not None
        )
        for s in sample_names
    }, orient='index').rename_axis(index='sample_name').reset_index()

    # improve condition labels:
    sample_table = sample_table.replace({
        "is_fullproteome": {"": "no", "_fullproteome": "yes", "_totalproteome": "yes"},
        "is_rerun": {"": "no", "_rerun": "yes"},
        "crosslink_status": {"nCL": "no", "CL": "yes"},
    })

    # decompose treatment
    sample_table["activated"] = sample_table["treatment_status"].str.contains("3HCD3CD28").replace({True: "yes", False: "no"})
    sample_table["torin"] = sample_table["treatment_status"].str.contains("Torin").replace({True: "yes", False: "no"})
    sample_table["library_type"] = sample_table["is_fullproteome"].replace({"no": "OOPS", "yes": "fullproteome"})
    sample_table["crosslinked"] = sample_table["crosslink_status"].values

    return sample_table
