"""The camde command.

  camde survey                  list the surveys
  camde survey M1 M3_N-S        write surveys/M1.csv and surveys/M3_N-S.csv ("all" writes all fifteen)
  camde score my_method         score the depths in my_method/M1.csv, my_method/M3_N-S.csv and so on

Run it from the root of the repository. How to write the files: src/camde/submissions.py or the README.
"""
import argparse
import sys
from pathlib import Path

from camde.itakpe.paths import DATA


def main(arguments=None):
    parser = argparse.ArgumentParser(prog="camde", description="CAMDE: get a survey, score a method.")
    commands = parser.add_subparsers(dest="command", required=True)
    survey = commands.add_parser("survey", help="write surveys as CSV files, or list them")
    survey.add_argument("names", nargs="*", metavar="NAME", help='survey names, or "all"; none lists them')
    score = commands.add_parser("score", help="score the depths in a folder of CSV files, one per survey")
    score.add_argument("folder", help="folder with one CSV file per survey, named after it (M1.csv)")
    args = parser.parse_args(arguments)
    if not Path(DATA).is_dir():
        sys.exit("Run this from the root of the CAMDE repository (the folder that holds README.md).")

    from camde.itakpe import surveys                    # imported here so that --help answers at once
    if args.command == "survey":
        if not args.names:
            print("\n".join(f"{name:<10}{s.about}" for name, s in surveys.SURVEYS.items()))
        names = list(surveys.SURVEYS) if args.names == ["all"] else args.names
        unknown = [name for name in names if name not in surveys.SURVEYS]
        if unknown:
            sys.exit(f"No survey named {', '.join(unknown)}. The surveys are {', '.join(surveys.SURVEYS)}.")
        for name in names:
            print(f"Wrote {surveys.write(name, 'surveys').as_posix()}: {surveys.SURVEYS[name].about}", flush=True)
        return

    from camde import submissions
    try:
        result = submissions.score_folder(args.folder)
    except ValueError as problem:
        sys.exit(f"Nothing was scored.\n{problem}")
    print(submissions.report(result))
    print(f"\nSaved in {submissions.save(result, args.folder).as_posix()}. "
          "Provisional: the surveys have no measurement noise yet.")


if __name__ == "__main__":
    main()
