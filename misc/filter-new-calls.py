#!/usr/bin/env python3

import argparse
import gzip
import sys
from collections import defaultdict
from contextlib import nullcontext


def open_text(path):
    if path == "-":
        return nullcontext(sys.stdin)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, encoding="utf-8")


def parse_info(value):
    info = {}
    for field in value.split(";"):
        if "=" in field:
            key, item = field.split("=", 1)
            info[key] = item
    return info


def raw_call(line, path, line_number):
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 6:
        raise ValueError(
            f"{path}:{line_number}: expected at least 6 tab-separated columns"
        )
    key = tuple(fields[:5])
    value = fields[5]
    if value == ".":
        return key, None
    parts = value.rsplit(":", 5)
    if len(parts) != 6:
        raise ValueError(f"{path}:{line_number}: malformed call field")
    return key, parts[0]


def merged_calls(line, path, line_number):
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 5:
        raise ValueError(
            f"{path}:{line_number}: expected at least 5 tab-separated columns"
        )
    info = parse_info(fields[3])
    for tag in ("VS", "VE", "AWALK"):
        if tag not in info:
            raise ValueError(f"{path}:{line_number}: missing {tag} in INFO")
    key = (fields[0], fields[1], fields[2], info["VS"], info["VE"])
    if not info["AWALK"]:
        return key, ()
    return key, tuple(info["AWALK"].split(","))


def add_population(path, population):
    merged = False
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                if line.startswith("#CHROM\t"):
                    merged = True
                continue
            if merged:
                key, alleles = merged_calls(line, path, line_number)
                population[key].update(alleles)
            else:
                key, allele = raw_call(line, path, line_number)
                if allele is not None:
                    population[key].add(allele)


def filter_query(path, population, output):
    total = missing = observed = novel = 0
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            total += 1
            key, allele = raw_call(line, path, line_number)
            if allele is None:
                missing += 1
            elif allele in population.get(key, ()):
                observed += 1
            else:
                novel += 1
                output.write(line)
                if not line.endswith("\n"):
                    output.write("\n")
    return total, missing, observed, novel


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Filter a --call table to alleles not observed in population "
            "--call tables or an mgutils.js merge table."
        )
    )
    parser.add_argument(
        "query",
        help="new sample's --call table; use - for stdin",
    )
    parser.add_argument(
        "population",
        nargs="+",
        help="raw --call tables or mgutils.js merge tables (.gz is supported)",
    )
    args = parser.parse_args()

    if args.query == "-" and "-" in args.population:
        parser.error("stdin cannot be both the query and a population table")

    population = defaultdict(set)
    try:
        for path in args.population:
            add_population(path, population)
        total, missing, observed, novel = filter_query(
            args.query, population, sys.stdout
        )
    except (OSError, UnicodeError, ValueError) as error:
        parser.exit(1, f"filter-new-calls.py: error: {error}\n")

    print(
        (
            f"[filter-new-calls] loci={total} observed={observed} "
            f"novel={novel} missing={missing}"
        ),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
