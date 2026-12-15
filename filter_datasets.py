from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile


PROJECT_DIR = Path(__file__).resolve().parent
RAW_DIR = PROJECT_DIR / "data" / "raw"
PROCESSED_DIR = PROJECT_DIR / "data" / "processed"

POSITIVE_INPUT = RAW_DIR / "neuropeptide_excel_NeuroPepV2_neuropeptide.fasta"
NEGATIVE_INPUT = (
    RAW_DIR / "uniprotkb_reviewed_true_AND_length_5_TO_2026_12_10.fasta"
)

POSITIVE_OUTPUT = PROCESSED_DIR / "positive_nr.fasta"
NEGATIVE_OUTPUT = PROCESSED_DIR / "negative_nr.fasta"

NEUROPEPTIDE_TERMS = re.compile(
    r"neuropeptide|proenkephalin|prodynorphin|pro[- ]?opiomelanocortin",
    re.IGNORECASE,
)


def read_fasta(file_path):
    header = None
    sequence_parts = []

    with file_path.open(encoding="utf-8", errors="replace") as file:
        for line in file:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence_parts)

                header = line
                sequence_parts = []
            else:
                sequence_parts.append(line)

    if header is not None:
        yield header, "".join(sequence_parts)


def write_fasta_record(file, header, sequence):
    file.write(header + "\n")
    for start in range(0, len(sequence), 60):
        file.write(sequence[start:start + 60] + "\n")   #60列是生物信息学的通行宽度


def require_wsl():
    if sys.platform.startswith("linux"):
        return
    raise RuntimeError(
        "This script must be run inside WSL/Linux. "
        f"Current platform: {sys.platform}"
    )   #不在Linux环境下会报错


def prepare_cd_hit():
    executable = shutil.which("cd-hit")
    if executable:
        return [executable]

    local_executable = Path.home() / ".local/opt/cd-hit/usr/bin/cd-hit"
    local_library_dir = Path.home() / ".local/opt/cd-hit/usr/lib/x86_64-linux-gnu"
    if local_executable.is_file() and os.access(local_executable, os.X_OK):
        return [
            "env",
            f"LD_LIBRARY_PATH={local_library_dir}",
            str(local_executable),
        ]

    raise RuntimeError(
        "CD-HIT was not found on PATH or in ~/.local/opt/cd-hit. "
        "Install CD-HIT or add cd-hit to PATH."
    )


def run_cd_hit(command, input_path, output_path):
    #使用 CD-HIT 按 90% 一致性去冗余
    result = subprocess.run(
        command
        + [
            "-i",
            str(input_path),
            "-o",
            str(output_path),
            "-c",
            "0.9",
            "-n",
            "5",
            "-l",
            "4",
            "-T",
            "0",
        ],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"CD-HIT 运行失败（退出码 {result.returncode}）:\n"
            f"{result.stdout[-2000:]}\n{result.stderr[-2000:]}"
        )


def prepare_inputs(positive_path, negative_path):
    #应用长度、大写、标题和交叉标签精确匹配过滤器
    positive_sequences = set()
    positive_cd_hit_records = 0
    positive_length_records = 0

    with positive_path.open("w", encoding="utf-8", newline="\n") as output:
        for header, sequence in read_fasta(POSITIVE_INPUT):
            sequence = sequence.upper()
            if not 5 <= len(sequence) <= 100:
                continue

            positive_length_records += 1
            if sequence in positive_sequences:
                continue

            positive_sequences.add(sequence)
            write_fasta_record(output, header, sequence)
            positive_cd_hit_records += 1

    negative_title_matches = 0
    negative_positive_overlaps = 0
    negative_cd_hit_records = 0
    negative_sequences = set()

    with negative_path.open("w", encoding="utf-8", newline="\n") as output:
        for header, sequence in read_fasta(NEGATIVE_INPUT):
            if not 5 <= len(sequence) <= 100:
                continue

            if NEUROPEPTIDE_TERMS.search(header):
                negative_title_matches += 1
                continue

            if sequence.upper() in positive_sequences:
                negative_positive_overlaps += 1
                continue

            sequence = sequence.upper()
            if sequence in negative_sequences:
                continue

            negative_sequences.add(sequence)
            write_fasta_record(output, header, sequence)
            negative_cd_hit_records += 1

    return (
        positive_cd_hit_records,
        positive_length_records,
        negative_cd_hit_records,
        negative_title_matches,
        negative_positive_overlaps,
    )


def main():
    require_wsl()
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    cd_hit_command = prepare_cd_hit()

    with tempfile.TemporaryDirectory(
        prefix="cdhit_work_",
        dir=PROCESSED_DIR,
    ) as temporary_directory:
        temporary_directory = Path(temporary_directory)
        positive_input = temporary_directory / "positive_input.fasta"
        negative_input = temporary_directory / "negative_input.fasta"
        positive_clustered = temporary_directory / "positive_nr.fasta"
        negative_clustered = temporary_directory / "negative_nr.fasta"

        (
            positive_input_records,
            positive_length_records,
            negative_input_records,
            negative_title_matches,
            negative_positive_overlaps,
        ) = prepare_inputs(positive_input, negative_input)

        run_cd_hit(cd_hit_command, positive_input, positive_clustered)
        run_cd_hit(cd_hit_command, negative_input, negative_clustered)

        # 只有在两个 CD-HIT 运行都成功完成后才替换最终文件
        os.replace(positive_clustered, POSITIVE_OUTPUT)
        os.replace(negative_clustered, NEGATIVE_OUTPUT)

    for obsolete_name in (
        "uniprot_header_term_matches.fasta",
        "positive_negative_overlap_removed.fasta",
        "neuropeptide_len5_100_uppercase.fasta",
        "uniprot_len5_100_no_neuropeptide_terms.fasta",
    ):
        obsolete_file = PROCESSED_DIR / obsolete_name
        if obsolete_file.exists():
            obsolete_file.unlink()

    positive_final_records = sum(1 for _ in read_fasta(POSITIVE_OUTPUT))
    negative_final_records = sum(1 for _ in read_fasta(NEGATIVE_OUTPUT))

    print(
        "Positive: "
        f"{positive_final_records} records after 90% CD-HIT "
        f"({positive_length_records} length-passing → {positive_input_records} unique)"
    )
    print(
        "Negative: "
        f"{negative_final_records} records after 90% CD-HIT "
        f"({negative_input_records} unique; excluded {negative_title_matches} title "
        f"matches, {negative_positive_overlaps} positive overlaps)"
    )
    print(f"Saved to: {PROCESSED_DIR}")


if __name__ == "__main__":
    main()
