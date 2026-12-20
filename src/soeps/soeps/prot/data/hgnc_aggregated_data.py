import os
from itertools import chain
from collections import Counter

import pandas as pd


# yay hardcoded paths
# reinventing new roots of all evil here
BASEDIR = os.environ.get(
    "OOPS_DATADIR",
    os.path.join(os.path.dirname(__file__), "../../../../../", "data/raw/", "OOPS_valeria/hgnc_aggregated/"),
)

METADATAS = {
    "hgnc_metadata",
    "peptide_information",
    "uniprot_assignments",
    "supplier_annotations",
}

SUFFIX = "hgnc_aggregated.tsv.gz"

DATASET_PREFIXES = {"KR20231128.dataset_2022", "KR20231128.dataset_2023_DDA_DIA"}


def load_dataset(dataset):
    """
    Return a dictionary with keys as in `METADATAS` and a key `data` containing measurements read from tables
    """

    assert dataset in DATASET_PREFIXES

    # get all files with prefix
    fns = [fn for fn in os.listdir(BASEDIR) if fn.startswith(dataset + ".")]
    metadata_fns = [
        f"{dataset}.{infix}.{SUFFIX}"
        for infix in METADATAS
    ]
    data_fns = [fn for fn in fns if fn not in metadata_fns]

    tbls = [
        pd.read_table(os.path.join(BASEDIR, fn), sep="\t", index_col=0).loc[lambda df: ~df.index.isna()]
        for fn in data_fns
    ]

    # sanity checks
    # lenghts of tables should be equal
    assert all(len(tbl) == len(tbls[0]) for tbl in tbls)
    # indices of tables should be equal -- including order
    assert all(
        (tbl.index == tbls[0].index).all()
        for tbl in tbls
    )
    # sanity check: no sample name should occur twice across the tables
    assert max(Counter(chain.from_iterable(
        tbl.columns
        for tbl in tbls
    )).values()) == 1

    tbl = pd.concat(tbls, axis=1)
    
    # fix "CD29" typo in column names
    tbl.columns = [
        col.replace("3HCD3CD29", "3HCD3CD28")
        for col in tbl.columns
    ]

    # Load metadata tables
    all_tables = {
        infix: pd.read_table(os.path.join(BASEDIR, f"{dataset}.{infix}.{SUFFIX}"), sep="\t", index_col=0)
        for infix in METADATAS
    }

    all_tables['data'] = tbl

    return all_tables
