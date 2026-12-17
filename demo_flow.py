# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Guided demonstration by default. Batch mode does not open windows."""
import argparse

from batch_demo import STAGES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--batch',action='store_true',help='Recompute everything including the report')
    mode.add_argument('--stage',choices=['all',*STAGES],help='Recompute a named stage')
    mode.add_argument('--interactive',action='store_true',help='Guided walkthrough (default)')
    parser.add_argument('--no-plots',action='store_true',help='Text-only walkthrough')
    args = parser.parse_args()
    if args.batch or args.stage:
        from batch_demo import run
        run(args.stage or 'all')
    else:
        from interactive_demo import walkthrough
        walkthrough(not args.no_plots)


if __name__=='__main__':
    try:
        main()
    except (KeyboardInterrupt,EOFError):
        print('\nWalkthrough closed.')
