from collections import Counter, defaultdict
from pathlib import Path
import csv
import random
import sys


PROJECT_DIR = Path(__file__).resolve().parent
PROCESSED_DIR = PROJECT_DIR / "data" / "processed"
SPLIT_DIR = PROJECT_DIR / "data" / "split"

POSITIVE_INPUT = PROCESSED_DIR / "positive_nr.fasta"
NEGATIVE_INPUT = PROCESSED_DIR / "negative_nr.fasta"
TRAIN_OUTPUT = SPLIT_DIR / "train.csv"
TEST_OUTPUT = SPLIT_DIR / "test.csv"

RANDOM_SEED = 42
TEST_FRACTION = 0.1

# 负样本集太小，无法在每个短长度上匹配正样本数量，改用区间匹配
LENGTH_BINS = ((5, 32), (33, 60), (61, 100))


def require_wsl():
    """Fail early when the script is not running inside WSL/Linux."""
    if sys.platform.startswith("linux"):
        return
    raise RuntimeError(
        "This script must be run inside WSL/Linux. "
        f"Current platform: {sys.platform}"
    )


def read_fasta(file_path, label):
    """Read FASTA records and attach the binary class label."""
    records = []
    header = None
    sequence_parts = []

    def save_record():
        sequence = "".join(sequence_parts).upper()
        records.append(
            {
                "id": header[1:].strip(),
                "sequence": sequence,
                "label": label, # 1 = 神经肽，0 = 非神经肽
                "length": len(sequence),
            }
        )

    with file_path.open(encoding="utf-8", errors="replace") as file:
        for line in file:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    save_record()
                header = line
                sequence_parts = []
            else:
                sequence_parts.append(line)

    if header is not None:
        save_record()

    return records


def find_length_bin(length):
    for lower, upper in LENGTH_BINS:
        if lower <= length <= upper:
            return f"{lower}-{upper}"
    raise ValueError(f"Sequence length {length} is outside the configured bins.")


def sample_negative_bin(positive_records, negative_records, lower, upper, rng):
    """Match negative counts to positives in one length range."""
    positive_counts = Counter(
        record["length"] for record in positive_records
        if lower <= record["length"] <= upper
    )
    available_by_length = defaultdict(list)

    for record in negative_records:
        if lower <= record["length"] <= upper:
            available_by_length[record["length"]].append(record)

    for records in available_by_length.values():
        rng.shuffle(records)

    selected = []
    deficits = {}

    # 优先匹配相同长度的序列
    for length in range(lower, upper + 1):
        target_count = positive_counts[length]
        candidates = available_by_length[length]
        take = min(target_count, len(candidates))
        selected.extend(candidates[:take])
        del candidates[:take]

        if target_count > take:
            deficits[length] = target_count - take

    # 不足再用附近长度的序列补充
    for target_length in sorted(deficits, reverse=True):
        missing = deficits[target_length]

        while missing:
            source_lengths = [
                length for length, candidates in available_by_length.items()
                if candidates
            ]
            if not source_lengths:
                raise ValueError(
                    f"Not enough negative samples in length bin {lower}-{upper}."
                )

            nearest_length = min(
                source_lengths,
                key=lambda length: (abs(length - target_length), length),
            )
            take = min(missing, len(available_by_length[nearest_length]))
            selected.extend(available_by_length[nearest_length][:take])
            del available_by_length[nearest_length][:take]
            missing -= take

    expected_count = sum(positive_counts.values())
    if len(selected) != expected_count:
        raise RuntimeError(
            f"Length bin {lower}-{upper} selected {len(selected)} negatives, "
            f"expected {expected_count}."
        )

    return selected


def allocate_test_counts(positive_records):
    """Allocate test counts across bins while reaching a 10% total exactly."""
    counts_by_bin = Counter(
        find_length_bin(record["length"]) for record in positive_records
    )
    total_test_count = round(len(positive_records) * TEST_FRACTION)
    exact_counts = {
        length_bin: count * TEST_FRACTION
        for length_bin, count in counts_by_bin.items()
    }
    test_counts = {
        length_bin: int(exact_count)
        for length_bin, exact_count in exact_counts.items()
    }
    remaining = total_test_count - sum(test_counts.values())

    bins_by_remainder = sorted(
        counts_by_bin,
        key=lambda length_bin: (
            exact_counts[length_bin] - test_counts[length_bin],
            length_bin,
        ),
        reverse=True,
    )
    for length_bin in bins_by_remainder[:remaining]:
        test_counts[length_bin] += 1

    return test_counts


def split_by_class_and_bin(positive_records, negative_records, rng):
    """Create balanced train and test sets, stratified by class and bin."""
    test_counts = allocate_test_counts(positive_records)
    train_records = []
    test_records = []

    for records in (positive_records, negative_records):
        records_by_bin = defaultdict(list)
        for record in records:
            records_by_bin[find_length_bin(record["length"])].append(record)

        for length_bin, bin_records in records_by_bin.items():
            rng.shuffle(bin_records)
            test_count = test_counts[length_bin]
            test_records.extend(bin_records[:test_count])
            train_records.extend(bin_records[test_count:])

    rng.shuffle(train_records)
    rng.shuffle(test_records)
    return train_records, test_records


def write_csv(file_path, records):
    fieldnames = ["id", "sequence", "label", "length", "length_bin"]

    with file_path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()

        for record in records:
            writer.writerow(
                {
                    **record,
                    "length_bin": find_length_bin(record["length"]),
                }
            )


def main():
    require_wsl()
    rng = random.Random(RANDOM_SEED)
    SPLIT_DIR.mkdir(parents=True, exist_ok=True)

    positive_records = read_fasta(POSITIVE_INPUT, label=1)
    negative_candidates = read_fasta(NEGATIVE_INPUT, label=0)

    sampled_negatives = []
    for lower, upper in LENGTH_BINS:
        sampled_negatives.extend(
            sample_negative_bin(
                positive_records,
                negative_candidates,
                lower,
                upper,
                rng,
            )
        )

    train_records, test_records = split_by_class_and_bin(
        positive_records,
        sampled_negatives,
        rng,
    )

    write_csv(TRAIN_OUTPUT, train_records)
    write_csv(TEST_OUTPUT, test_records)

    train_labels = Counter(record["label"] for record in train_records)
    test_labels = Counter(record["label"] for record in test_records)
    print(
        f"Train: {len(train_records)} rows {dict(train_labels)} | "
        f"Test: {len(test_records)} rows {dict(test_labels)}"
    )
    print(f"Saved to: {SPLIT_DIR}")


if __name__ == "__main__":
    main()
