from pyhpo.similarity.base import SimScore, SimilarityBase
from pyhpo import Ontology, HPOSet
import math
from typing import List
import pyhpo
class CustomSimJaccardIC(SimilarityBase):

    def __call__(
        self,
        term1: 'pyhpo.HPOTerm',
        term2: 'pyhpo.HPOTerm',
        kind: str,
        dependencies: List[float]
    ) -> float:
        if term1 == term2:
            return 1.0

        common = sum([
            1 for x in
            term1.common_ancestors(term2)
        ])
        union = sum([
            1 for x in
            (term1.all_parents | term2.all_parents)
        ])
        if term1 in term2.all_parents and term2 in term1.all_parents:
            union +=0
        elif term1 in term2.all_parents:
            union +=1
        elif term2 in term1.all_parents:
            union+=1
        else:
            union +=2
        try:
            return common/union
        except ZeroDivisionError:
            return 0.0
SimScore.register('custom_jaccardMine', CustomSimJaccardIC)



class CustomJaccardIC(SimilarityBase):
    # For demo purposes, we will just check for equality

    #dependencies = ['resnik', 'lin']

    def __call__(
        self,
        term1: 'pyhpo.HPOTerm',
        term2: 'pyhpo.HPOTerm',
        kind: str,
        dependencies: List[float]
    ) -> float:

        if term1 == term2:
            return 1.0

        common = sum([
            x.information_content[kind] for x in
            term1.common_ancestors(term2)
        ])
        union = sum([
            x.information_content[kind] for x in
            (term1.all_parents | term2.all_parents)
        ])
        if term1 in term2.all_parents and term2 in term1.all_parents:
            union +=0
        elif term1 in term2.all_parents:
            union += term2.information_content[kind]
        elif term2 in term1.all_parents:
            union+= term1.information_content[kind]
        else:
            union += (term1.information_content[kind] + term2.information_content[kind])
        try:
            return common/union
        except ZeroDivisionError:
            return 0.0
SimScore.register('custom_jaccardIC', CustomJaccardIC)

class CustomSimJaccard(SimilarityBase):

    def __call__(
        self,
        term1: 'pyhpo.HPOTerm',
        term2: 'pyhpo.HPOTerm',
        kind: str,
        dependencies: List[float]
    ) -> float:
        if term1 == term2:
            return 1.0

        common = sum([
            1 for x in
            term1.common_ancestors(term2)
        ])
        union = sum([
            1 for x in
            (term1.all_parents | term2.all_parents)
        ])
        try:
            return common/union
        except ZeroDivisionError:
            return 0.0
SimScore.register('custom_jaccard', CustomSimJaccard)
