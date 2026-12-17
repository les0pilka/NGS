"""Admission and diagnostics for individual JVMs in a quality step."""
import re

from . import calling, resource_manager as rm
from .caller_profiles import stage
from .io import atomic, encoded
from .validation import HistoryError


class JavaMemoryError(HistoryError):
    """The failed tool itself reported memory exhaustion."""


def java_environment(plan, *, headless=False):
    # After Conda activation. In particular, Qualimap uses JAVA_OPTS *instead*
    # of --java-mem-size, and HotSpot applies _JAVA_OPTIONS after command flags.
    return ['env', *(['-u', 'DISPLAY'] if headless else []),
            '-u', '_JAVA_OPTIONS', '-u', 'JDK_JAVA_OPTIONS', '-u', 'JAVA_OPTS',
            f'JAVA_TOOL_OPTIONS=-XX:ActiveProcessorCount={plan["threads"]}']


_OOM = re.compile(
    rb'(^|\s)java\.lang\.OutOfMemoryError\b|'
    rb'^\s*(WARNING: out of memory!|Java heap space|GC overhead limit exceeded|'
    rb'Could not reserve enough space for object heap)\s*$', re.I)


def _memory_error(log, start):
    # The same log may contain successful GATK invocations and samtools output.
    with log.open('rb') as stream:
        stream.seek(start)
        return any(_OOM.search(line) for line in iter(lambda: stream.readline(65536), b''))


class QualityRunner(calling.Runner):
    def __init__(self, directory, tool, memory_mb, threads, notify):
        super().__init__(directory)
        self.tool = tool
        self.memory_mb = memory_mb
        self.threads = threads
        self.notify = notify
        self.resource_path = directory/'resource-plan.json'
        self.resources = dict(resource_model=rm.MODEL, tool=tool, decisions=[])
        self.java_argv = None

    def _record(self, status, **details):
        self.resources['decisions'][-1].update(status=status, **details)
        self.resources['status'] = status
        atomic(self.resource_path, encoded(self.resources, True))

    def java(self, label, command):
        self.check()
        self.java_argv = None
        decisions = self.resources['decisions']
        try:
            plan = rm.java_policy(self.tool, memory_mb=self.memory_mb, threads=self.threads)
        except rm.ResourceError as exc:
            decisions.append(dict(exc.evidence, label=label))
            self._record('blocked', reason=str(exc))
            raise
        decisions.append(dict(plan, label=label, command_number=len(self.commands)+1))
        self._record('running')
        try:
            message = (f'{label} · Java heap до {plan["heap_mb"]} МиБ из {plan["memory_mb"]} МиБ'
                       f' · вне heap {plan["native_reserve_mb"]} МиБ · резерв ОС {plan["system_reserve_mb"]} МиБ'
                       f' · CPU {plan["threads"]}')
            if plan['memory_warning']:
                message = plan['memory_warning'] + '\n' + message
            with self.log.open('a', encoding='utf8') as log:
                log.write(message + '\n')
            self.notify(message)
            self.java_argv = command(plan)
            start = self.log.stat().st_size
            failure = None
            try:
                self.run(stage(label, self.java_argv))
            except HistoryError as exc:
                failure = exc
            # A wrapper may swallow a JVM failure and leave partial results.
            if _memory_error(self.log, start):
                raise JavaMemoryError(
                    f'{failure or label}. Java сообщила о нехватке памяти (OOM). '
                    f'Лимит heap {plan["heap_mb"]} МиБ, бюджет {plan["memory_mb"]} МиБ.') from failure
            if failure:
                raise failure
        except (calling.Cancelled, KeyboardInterrupt):
            self._record('cancelled')
            raise
        except Exception as exc:
            self._record('failed', reason=str(exc))
            raise
        self._record('succeeded')
