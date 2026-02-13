import os
import sys
import csv
import matplotlib.pyplot as plt

def get_size(p):
    try:
        return os.path.getsize(p) / (1024 * 1024)
    except:
        return 0

def main():
    if len(sys.argv) < 5:
        sys.exit(1)

    base_dir, input_csv, out_csv, out_plot = sys.argv[1:5]
    
    mapping = {'mupbwt': 'mupbwt', 'mupbwtc': 'mupbwt2'}
    folders = list(mapping.keys())
    labels = list(mapping.values())
    
    chroms = []
    with open(input_csv, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            chroms.append(row['panel'])

    data = []
    for c in chroms:
        row = {'chromosome': c}
        for fld in folders:
            path = os.path.join(base_dir, fld, c, f"{c}.ser")
            row[mapping[fld]] = get_size(path)
        data.append(row)

    with open(out_csv, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['chromosome'] + labels)
        writer.writeheader()
        writer.writerows(data)

    c_labels = [d['chromosome'] for d in data]
    m1 = [d['mupbwt'] for d in data]
    m2 = [d['mupbwt2'] for d in data]

    x = range(len(c_labels))
    w = 0.35
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.bar([i - w/2 for i in x], m1, w, label='mupbwt')
    ax.bar([i + w/2 for i in x], m2, w, label='mupbwt2')

    ax.set_ylabel('MB')
    ax.set_xticks(x)
    ax.set_xticklabels(c_labels, rotation=45)
    ax.legend()
    
    plt.tight_layout()
    plt.savefig(out_plot, dpi=500)

if __name__ == "__main__":
    main()
