import shlex

import rich_click as click
from loguru import logger

from PlasMAAG.samples import HEADERS, iter_samples


class OneOrMoreSnakemakeArguments(click.ParamType):
    name = "str"

    def convert(self, value, param, ctx):
        try:
            return shlex.split(value)
        except ValueError as exc:
            self.fail(str(exc), param, ctx)


class WssFile(click.ParamType):
    name = "sample table"

    def __init__(self, mode):
        self.headers = HEADERS[mode]

    def convert(self, value, param, ctx):
        try:
            samples = iter_samples(value, self.headers, check_paths=True)
            count = sum(1 for _ in samples)
        except (OSError, ValueError) as exc:
            self.fail(str(exc), param, ctx)

        logger.info("Validated {} sample(s) in {}", count, value)
        return value
