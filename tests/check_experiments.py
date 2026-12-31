"""All 49 class exports must be valid witnesses for the selected member."""

import json
import sys

from tools.verify import replay


def main():
    count = 0
    for line in sys.stdin:
        receipt = json.loads(line)
        result = replay(receipt)
        if result["status"] != "certified" or result["law"] != "spin_crossing":
            raise ArithmeticError("invalid laboratory export")
        count += 1
    if count != 49:
        raise ArithmeticError("incomplete laboratory test")
    print(f"{count} independently replayed quantum exports")


if __name__ == "__main__":
    main()
