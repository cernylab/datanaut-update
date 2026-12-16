"""--set NAME=VALUE overrides of the PARAMETERS block at the top of a script (used by the
weekly driver; the defaults stay documented in the script). A parameter that is a list
takes comma-separated values; numbers are converted to the type of the default."""
import argparse


def add_argument(ap):
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="override a parameter of the PARAMETERS block (repeatable)")


def apply(namespace, sets):
    for item in sets:
        if "=" not in item:
            raise argparse.ArgumentTypeError("--set needs NAME=VALUE: " + item)
        name, value = item.split("=", 1)
        if name not in namespace or not name.isupper():
            raise argparse.ArgumentTypeError("unknown parameter: " + name)
        default = namespace[name]
        if isinstance(default, (list, tuple)):
            namespace[name] = [v for v in value.split(",") if v]
        elif isinstance(default, bool):
            namespace[name] = value.lower() in ("1", "true", "yes")
        elif isinstance(default, int):
            namespace[name] = int(value)
        elif isinstance(default, float):
            namespace[name] = float(value)
        else:
            namespace[name] = value
