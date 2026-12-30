# -*- coding: utf-8 -*-
from JenTrace.core.catalog import sellmeierDispForm, OPT_GLASS

coef= sellmeierDispForm (OPT_GLASS['N-SF5'],1060.0)
print(coef)

