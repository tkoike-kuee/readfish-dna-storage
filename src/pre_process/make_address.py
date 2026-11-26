
from itertools import product
from Bio import SeqIO
from tqdm import tqdm
import argparse
import random
import re
import os

def load_codewords(data_dir, template_path):
    template_seq = SeqIO.read(template_path, "fasta").seq
    with open(data_dir + "gc1_codewords.txt", "r") as f:
        low_gc = [line.strip() for line in f.readlines() if line.strip()]
    with open(data_dir + "gc2_codewords.txt", "r") as f:
        high_gc = [line.strip() for line in f.readlines() if line.strip()]
    return template_seq, low_gc, high_gc

def permutate_address(template_seq, candidate_codewords, positions, seed):
    random.seed(seed)
    random.shuffle(candidate_codewords)
    for (start, end), code in zip(positions, candidate_codewords):
        template_seq = template_seq[:start] + code + template_seq[end:]
    return template_seq


def main(data_dir, template_path, seed, save_dir, num):
    template_seq, low_gc, high_gc = load_codewords(data_dir, template_path)
    low_gc_pattern = r"NNN"
    high_gc_pattern = r"nnn"
    low_gc_positions = [m.span() for m in re.finditer(low_gc_pattern, str(template_seq))]
    high_gc_positions = [m.span() for m in re.finditer(high_gc_pattern, str(template_seq))]

    if num == 1:
        seq = permutate_address(template_seq, low_gc, low_gc_positions, seed)
        forward_address = permutate_address(seq, high_gc, high_gc_positions, seed)
        SeqIO.write(SeqIO.SeqRecord(forward_address, id="forward_address", description=""), save_dir + "forward_address.fasta", "fasta")
        reverse_address = forward_address[::-1]
        SeqIO.write(SeqIO.SeqRecord(reverse_address, id="reverse_address", description=""), save_dir + "reverse_address.fasta", "fasta")
        print(forward_address)
        print(reverse_address)
    else:
        forward_records = []
        reverse_records = []
        for i in tqdm(range(num), desc="Generating addresses"):
            seq = permutate_address(template_seq, low_gc, low_gc_positions, seed + i)
            forward_address = permutate_address(seq, high_gc, high_gc_positions, seed + i)
            forward_records.append(SeqIO.SeqRecord(forward_address, id=f"forward_address_{i}", description=""))
            reverse_address = forward_address[::-1]
            reverse_records.append(SeqIO.SeqRecord(reverse_address, id=f"reverse_address_{i}", description=""))
        SeqIO.write(forward_records, save_dir + "forward_addresses.fasta", "fasta")
        SeqIO.write(reverse_records, save_dir + "reverse_addresses.fasta", "fasta")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate shift-avoiding addresses")
    parser.add_argument("--data_dir", type=str, default=None, help="Directory containing template and codewords")
    parser.add_argument("--template", type=str, default=None, help="Template sequence file name")
    parser.add_argument("--seed", type=int, default=None, help="Random seed for reproducibility")
    parser.add_argument("--save_dir", type=str, default=None, help="Directory to save generated addresses")
    parser.add_argument("--num", type=int, default=1, help="Number of address pairs to generate")
    args = parser.parse_args()

    if args.seed is None:
        args.seed = random.randint(0, 1000000)

    if args.data_dir is None:
        args.data_dir = os.environ["DATA_DIR"]
    if args.save_dir is None:
        args.save_dir = args.data_dir
    if args.template is not None:
        args.template = os.path.join(args.data_dir, "template.fasta")
    main(args.data_dir, args.template, args.seed, args.save_dir, args.num)