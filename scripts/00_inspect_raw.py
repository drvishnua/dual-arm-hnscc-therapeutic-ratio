import os
import pandas as pd

raw_dir = "raw"

files = {
    "radbionet_hnscc_radioresistance.csv": ",",
    "radbionet_mucositis.csv": ",",
    "radbionet_protectors.csv": ",",
    "HNSC_survival.txt": "\t",
    "HiSeqV2.gz": "\t",
}

for fname, sep in files.items():
    path = os.path.join(raw_dir, fname)
    print("=" * 60)
    print(f"FILE: {fname}")
    if not os.path.exists(path):
        print("  ❌ NOT FOUND! Check the exact filename.")
        continue

    # Read only the first 5 rows so HiSeqV2.gz loads in 1 second
    df = pd.read_csv(path, sep=sep, nrows=5)
    print(f"  Preview shape: {df.shape[0]} rows shown x {df.shape[1]} columns")
    print(f"  First 10 columns: {list(df.columns[:10])}")
    print(df.iloc[:3, :5])