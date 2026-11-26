from Bio import SeqIO
from Bio import Align
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import argparse
import subprocess
import os
import json
import sys


def init_worker():
    global aligner
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"


def process_record(record, forward_address, reverse_address, enable_log):
    sequence_reads = str(record.seq)
    rc_sequence_reads = str(record.seq.reverse_complement())

    forward_align = aligner.align(sequence_reads, forward_address)[0]
    rc_forward_align = aligner.align(rc_sequence_reads, forward_address)[0]

    if forward_align.score > rc_forward_align.score:
        orientation = "forward"
        working_seq = sequence_reads
        forward_final = forward_align
        reverse_align = aligner.align(sequence_reads, reverse_address)[0]
    else:
        orientation = "reverse"
        working_seq = rc_sequence_reads
        forward_final = rc_forward_align
        reverse_align = aligner.align(rc_sequence_reads, reverse_address)[0]

    payload_start = int(forward_final.coordinates[0, -1])
    payload_end = int(reverse_align.coordinates[0, 0])

    f = forward_final.counts()
    r = reverse_align.counts()

    log_message = None
    forward_alignment_text = None
    reverse_alignment_text = None

    if enable_log:
        log_message = (
            f"Record ID: {record.id}, Start: {payload_start}, End: {payload_end}, "
            f"Length: {payload_end - payload_start}, "
            f"Score: {forward_final.score}|{reverse_align.score}, "
            f"match_rate: {f.identities/len(forward_address)}|{r.identities/len(reverse_address)}"
        )
        forward_alignment_text = f"Forward Alignment:\n{forward_final}\n"
        reverse_alignment_text = f"Reverse Alignment:\n{reverse_align}\n"

    json_data = {
        "record_id": record.id,
        "start": payload_start,
        "end": payload_end,
        "length": payload_end - payload_start,
        "score": {
            "forward": float(forward_final.score),
            "reverse": float(reverse_align.score),
        },
        "match_rate": {
            "forward": float(f.identities / (f.identities+f.mismatches+f.gaps) if len(forward_address) > 0 else 0),
            "reverse": float(r.identities / (r.identities+r.mismatches+r.gaps) if len(reverse_address) > 0 else 0),
        },
        "orientation": orientation,
    }

    trimmed_seq = working_seq[payload_start:payload_end]

    fasta_text = None
    if len(trimmed_seq) > 0:
        fasta_text = f">{record.description}\n{trimmed_seq}\n"

    return {
        "json_data": json_data,
        "log_message": log_message,
        "forward_alignment_text": forward_alignment_text,
        "reverse_alignment_text": reverse_alignment_text,
        "fasta_text": fasta_text,
    }


def main():
    parser = argparse.ArgumentParser(description="Trim FASTQ sequences.")
    parser.add_argument("-i", "--input", required=True, help="Input FASTQ file")
    parser.add_argument("-f", "--forward", required=True, help="Forward address FASTA file")
    parser.add_argument("-r", "--reverse", required=True, help="Reverse address FASTA file")
    parser.add_argument("-o", "--output", required=True, help="Output FASTQ file")
    parser.add_argument("--log", action="store_true", help="Generate log file")
    parser.add_argument("--threads", type=int, default=8, help="Number of threads")
    parser.add_argument("--queue-size", type=int, default=4, help="In-flight tasks (default: threads * 4)")
    args = parser.parse_args()

    input_file = args.input
    forward_address = str(SeqIO.read(args.forward, "fasta").seq)
    reverse_address = str(SeqIO.read(args.reverse, "fasta").seq)
    output_file = args.output

    queue_size = args.queue_size if args.queue_size > 0 else args.threads * 4

    log_handle = None
    if args.log:
        log_file = os.path.splitext(output_file)[0] + ".log"
        log_handle = open(log_file, "w")

    json_file = os.path.splitext(output_file)[0] + ".json"

    total = int(subprocess.check_output(
        f"grep -c '^>' {input_file}", shell=True
    ))
    try:
        with open(output_file, "w") as out_handle, open(json_file, "w") as json_handle:
            with ProcessPoolExecutor(
                max_workers=args.threads,
                initializer=init_worker
            ) as executor:
                record_iter = SeqIO.parse(input_file, "fasta")
                futures = set()

                pbar = tqdm(
                    desc="Processing sequences",
                    unit="reads",
                    file=sys.stderr,
                    dynamic_ncols=True,
                    mininterval=0.1,
                    total=total
                )

                try:
                    while True:
                        while len(futures) < queue_size:
                            try:
                                record = next(record_iter)
                            except StopIteration:
                                break

                            futures.add(
                                executor.submit(
                                    process_record,
                                    record,
                                    forward_address,
                                    reverse_address,
                                    args.log,
                                )
                            )

                        if not futures:
                            break

                        done, futures = wait(futures, return_when=FIRST_COMPLETED)

                        for future in done:
                            result = future.result()

                            json.dump(result["json_data"], json_handle)
                            json_handle.write("\n")

                            if args.log and log_handle is not None:
                                print(result["log_message"])
                                log_handle.write(result["log_message"] + "\n")
                                log_handle.write(result["forward_alignment_text"])
                                log_handle.write(result["reverse_alignment_text"])

                            if result["fasta_text"] is not None:
                                out_handle.write(result["fasta_text"])

                            pbar.update(1)
                finally:
                    pbar.close()
    finally:
        if log_handle is not None:
            log_handle.close()

    print("Finished.")


if __name__ == "__main__":
    main()