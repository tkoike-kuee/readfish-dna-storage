from functools import partial

from readfish.plugins._parasail_aligner import Aligners, _Aligner

Aligner = partial(_Aligner, Aligners.PARASAIL)
