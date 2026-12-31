'''Generation of stereomers and conformers on several CPU cores

The work is divided into independent tasks: the possible stereomers of a
complex, one conformer of a stereomer, and the removal of duplicates among the
conformers of a stereomer. Every conformer has its own random seed, which
depends on the stereomer only. The structures are therefore the same for any
number of cores (unless a time limit for conformers is set).
'''

#%% Imports

import heapq
import multiprocessing
import os
import signal
import sys
import threading
import time
import warnings
import zlib
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from concurrent.futures.process import BrokenProcessPool
from contextlib import contextmanager
from multiprocessing import connection
from pickle import dumps, loads

from ._smiles_parsing import MolToSmiles
from ._stereomer_search import StereomerSearch


# time (s) of work in the main process before others are started: their start
# takes about as long
InlineTime = 1.0

# number of possible stereomers that are prepared in one task
ChunkSize = 4

# numerical libraries must not start threads of their own in every process
_ThreadVariables = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')


class GenerationError(Exception):
    '''The generation cannot go on; the message is meant for the user'''


def CountCores():
    '''Number of CPU cores (hardware threads) that this process may use; on
    a cluster this can be less than the machine has'''
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError: # Windows, macOS
        return os.cpu_count() or 1


#%% Tasks (run in any process)

def _GetSeed(X):
    '''Random seed of a stereomer: does not depend on the other stereomers
    and complexes of the run'''
    return zlib.crc32(f'{MolToSmiles(X.mol)}|{X.geom}'.encode()) % 2147483647


def _GetCandidates(blob, params):
    '''SMILES of the possible stereomers of a complex'''
    exhaustive = params.get('exhaustive')
    groups, _ = loads(blob)._GetCandidates(params['regime'], params['trans_cycle'],
                                           True if exhaustive else params['mer_rule'],
                                           'label' if exhaustive else 'filter')
    return list(dict.fromkeys(smiles for group in groups for smiles, _ in group))


def _Prepare(blob, smiles):
    '''Creates complexes from SMILES: the slow step of a stereomer search'''
    X = loads(blob)
    return {text: X._NewLike(text) for text in smiles}


def _Search(blob, prepared, params):
    '''Finds the stereomers of a complex'''
    X = loads(blob)
    X._prepared = prepared
    if params.get('exhaustive'):
        return X._GetAllStereomers(params['regime'], not params['get_enantiomers'],
                                   params['trans_cycle'])
    return X.GetStereomers(params['regime'], not params['get_enantiomers'],
                           params['trans_cycle'], params['mer_rule'])


def _Embed(blob, i, seed):
    '''Generates the i-th conformer of a stereomer, the same one as
    ``AddConformers(randomSeed = seed)`` except for rounding. Returns its data (None if it was
    not found) and whether the time limit was the reason'''
    X = loads(blob)
    flag = X.AddConformer(randomSeed = X._GetConformerSeed(seed, i))
    return (None if flag == -1 else X._GetConformerData(flag)), X._out_of_time


def _Select(blob, found, rmsThresh):
    '''Numbers of the conformers that are left without duplicates'''
    return loads(blob)._SetConformers(found, rmsThresh)


def _TryStereomer(blob, numConfs, rmsThresh, seed):
    '''Record of one stereomer of an exhaustive search without the complex,
    and the data of its conformers'''
    X = loads(blob)
    record = StereomerSearch._GetRecord(X, numConfs, rmsThresh = rmsThresh, randomSeed = seed)
    del record['complex']
    return record, [X._GetConformerData(i) for i in range(X.GetNumConformers())]


#%% Processes

def _StartWorker():
    '''Prepares a new process'''
    # Ctrl+C reaches all processes of the terminal: end at once and silently,
    # also in the middle of an RDKit function
    signal.signal(signal.SIGINT, signal.SIG_DFL)
    # do not stay behind if the main process was killed (Python >= 3.8)
    parent = getattr(multiprocessing, 'parent_process', lambda: None)()
    if parent is not None:
        def watch():
            connection.wait([parent.sentinel])
            os._exit(1)
        threading.Thread(target = watch, daemon = True).start()


def _Call(func, args):
    '''Runs a task in a worker process; returns the result and the warnings'''
    with warnings.catch_warnings(record = True) as caught:
        warnings.simplefilter('always')
        result = func(*args)
    return result, [(str(w.message), w.category) for w in caught]


@contextmanager
def _SingleThreaded():
    '''Processes that are started inside use one thread each'''
    old = {key: os.environ.get(key) for key in _ThreadVariables}
    os.environ.update({key: '1' for key in _ThreadVariables})
    try:
        yield
    finally:
        for key, value in old.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


class _Pool():
    '''Processes for the tasks. They are started in the same way on all
    platforms ("spawn"): copies of a process with threads, such as that of
    the GUI, are not safe'''

    def __init__(self, cores):
        self._executor = ProcessPoolExecutor(cores, multiprocessing.get_context('spawn'),
                                             _StartWorker)

    def Submit(self, func, args):
        with _SingleThreaded(): # processes are started by "submit"
            return self._executor.submit(_Call, func, args)

    def Close(self):
        self._executor.shutdown()

    def Terminate(self):
        '''Ends the processes without waiting for their tasks'''
        for process in list((getattr(self._executor, '_processes', None) or {}).values()):
            process.terminate()
        self._executor.shutdown(wait = False)


#%% Generation

class _Task():
    '''A function call and what to do with its result'''

    def __init__(self, func, args, done, name, obsolete = None):
        self.func, self.args, self.done, self.name = func, args, done, name
        # returns True if the result is not needed any more
        self.obsolete = obsolete or (lambda: False)


class _System():
    '''State of one complex of the run'''

    def __init__(self, k, name):
        self.k = k
        self.name = name
        self.prepared = {} # possible stereomers
        self.Xs = []
        self.blobs = []   # stereomers as they are sent to the processes
        self.found = []   # results of _Embed for each stereomer
        self.records = [] # exhaustive search only
        self.left = 0     # number of unfinished stereomers


class _Generation():
    '''See :func:`Generate`'''

    def __init__(self, systems, params, cores, save):
        self.params = params
        self.cores = min(cores, 61) if sys.platform == 'win32' else cores # limit of Windows
        self.save = save
        self.pool = None
        self.time = 0 # spent on tasks in the main process
        self.tasks = [] # heap of (priority, number, task)
        self.n = 0
        self.slim = slim = {key: params.get(key) for key in ('regime', 'exhaustive', 'mer_rule',
                                                            'trans_cycle', 'get_enantiomers')}
        for k, (name, X) in enumerate(systems.items()):
            S = _System(k, name)
            if params['regime'] == 'none':
                if X.err_init:
                    raise GenerationError(f'{name}:\n{X.err_init}')
                self.Add((k, -1), _Task(list, ([X],), lambda Xs, S = S: self.OnSearch(S, Xs), name))
            else:
                if not X._IsLegacyNumbering():
                    X.GetTemplate() # the stereomers inherit it
                blob = dumps(X)
                self.AddSearch(S, _GetCandidates, (blob, slim),
                               lambda smiles, S = S, blob = blob: self.OnCandidates(S, blob, smiles))

    def Add(self, priority, task):
        '''Adds a task; the lowest priority comes first'''
        heapq.heappush(self.tasks, (priority, self.n, task))
        self.n += 1

    def AddSearch(self, S, func, args, done):
        '''Adds a part of the stereomer search. If there are several processes,
        it comes before the conformers of the previous complex, so that they do
        not run out of tasks'''
        self.Add((S.k - (self.cores > 1), -1), _Task(func, args, done, S.name))

    # results of the tasks

    def OnCandidates(self, S, blob, smiles):
        '''Continues with the preparation of the possible stereomers'''
        def search():
            self.AddSearch(S, _Search, (blob, S.prepared, self.slim),
                           lambda Xs: self.OnSearch(S, Xs))
        def done(prepared):
            S.prepared.update(prepared)
            if len(S.prepared) == len(smiles):
                search()
        if not smiles:
            search()
        for i in range(0, len(smiles), ChunkSize):
            self.AddSearch(S, _Prepare, (blob, smiles[i:i + ChunkSize]), done)

    def OnSearch(self, S, Xs):
        '''Continues with the conformers of the stereomers'''
        num_confs, rms_thresh = self.params['num_confs'], self.params['rms_thresh']
        S.prepared = {}
        S.Xs, S.left = Xs, len(Xs)
        S.blobs, S.records = [None]*len(Xs), [None]*len(Xs)
        S.found = [[None]*num_confs for X in Xs]
        exhaustive = self.params.get('exhaustive') and self.params['regime'] != 'none'
        for iso, X in enumerate(Xs):
            seed = _GetSeed(X)
            if exhaustive:
                self.Add((S.k, 0, iso),
                         _Task(_TryStereomer, (dumps(X), num_confs, rms_thresh, seed),
                               lambda result, iso = iso: self.OnRecord(S, iso, *result), S.name))
                continue
            X._RaiseErrorInit()
            X._SetEmbedding()
            S.blobs[iso] = dumps(X)
            for i in range(num_confs):
                # the first conformers of all stereomers come first: a
                # stereomer is given up if they are out of time
                self.Add((S.k, i, iso),
                         _Task(_Embed, (S.blobs[iso], i, seed),
                               lambda result, iso = iso, i = i: self.OnConformer(S, iso, i, result),
                               S.name, lambda iso = iso: self.IsGivenUp(S, iso)))
        if not Xs:
            self.Finish(S)

    def IsGivenUp(self, S, iso):
        '''The first conformer of the stereomer was out of time'''
        first = S.found[iso][0]
        return first is not None and first[0] is None and first[1]

    def OnConformer(self, S, iso, i, result):
        '''Continues when all conformers of a stereomer were tried'''
        found = S.found[iso]
        found[i] = result or (None, True) # no result: the stereomer was given up
        if any(item is None for item in found):
            return
        if self.params['rms_thresh'] == -1 or sum(data is not None for data, _ in found) < 2:
            self.OnSelection(S, iso, range(len(found)))
        else:
            self.Add((S.k, -1, iso),
                     _Task(_Select, (S.blobs[iso], found, self.params['rms_thresh']),
                           lambda idxs: self.OnSelection(S, iso, idxs), S.name))

    def OnSelection(self, S, iso, idxs):
        '''Gives the conformers to the stereomer'''
        S.Xs[iso]._SetConformers([S.found[iso][i] for i in idxs])
        S.Xs[iso].OrderConfsByEnergy()
        S.found[iso] = S.blobs[iso] = None
        self.FinishStereomer(S)

    def OnRecord(self, S, iso, record, confs):
        '''Result for one stereomer of an exhaustive search'''
        if confs:
            S.Xs[iso]._SetConformers([(data, False) for data in confs])
        record['complex'] = S.Xs[iso]
        S.records[iso] = record
        self.FinishStereomer(S)

    def FinishStereomer(self, S):
        S.left -= 1
        if not S.left:
            self.Finish(S)

    def Finish(self, S):
        '''Saves the complex'''
        exhaustive = self.params.get('exhaustive') and self.params['regime'] != 'none'
        self.save(S.name, S.Xs, StereomerSearch.FromRecords(S.records) if exhaustive else None)

    # main loop

    def Run(self):
        '''Works until there are no tasks'''
        running = {}
        try:
            while self.tasks or running:
                if self.pool is None and self.cores > 1 and self.time > InlineTime:
                    self.pool = _Pool(self.cores)
                # a short queue: later results can add more urgent tasks
                while self.tasks and len(running) < 2*self.cores:
                    task = heapq.heappop(self.tasks)[2]
                    if task.obsolete():
                        self.Finalize(task, None)
                    elif self.pool is None:
                        t0 = time.time()
                        self.Finalize(task, self.Try(task, task.func, *task.args))
                        self.time += time.time() - t0
                        break
                    else:
                        running[self.pool.Submit(task.func, task.args)] = task
                if running:
                    # with a time limit, since Windows does not interrupt an
                    # endless wait by Ctrl+C
                    for future in wait(running, timeout = 0.5, return_when = FIRST_COMPLETED)[0]:
                        task = running.pop(future)
                        result, messages = self.Try(task, future.result)
                        for text, category in messages:
                            warnings.warn(text, category)
                        self.Finalize(task, result)
        except BrokenProcessPool:
            self.pool.Terminate()
            time.sleep(0.5) # Ctrl+C can reach the other processes first
            raise GenerationError('one of the processes has ended unexpectedly, possibly because '
                                  'the memory is full; the complexes that were reported above are '
                                  'saved. Try again with a smaller number of --cores')
        except BaseException:
            if self.pool is not None:
                self.pool.Terminate()
            raise
        if self.pool is not None:
            self.pool.Close()

    def Finalize(self, task, result):
        self.Try(task, task.done, result)

    def Try(self, task, func, *args):
        '''A ValueError of the package describes what is wrong with the input'''
        try:
            return func(*args)
        except ValueError as e:
            raise GenerationError(f'{task.name}:\n{e}')


def Generate(systems, params, cores, save):
    '''Generates stereomers and conformers of several complexes

    Arguments:
        systems (Dict[str, Complex]): the complexes by their names
        params (dict): checked parameters of the command-line tool
        cores (int): number of CPU cores to use. Other processes are not
            started for one core and for short jobs
        save (Callable[[str, List[Complex], Optional[StereomerSearch]], None]):
            called for each complex as soon as it is ready, with its name,
            its stereomers and the results of the exhaustive search. The
            order of the complexes can be different from that in "systems"

    Raises:
        GenerationError: with the name of the complex, if something is wrong
            with it
    '''
    _Generation(systems, params, cores, save).Run()
