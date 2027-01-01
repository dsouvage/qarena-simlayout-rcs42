from kernel_model import *

@lru_cache(1)
def catalog():
    return list(blocks(6))
