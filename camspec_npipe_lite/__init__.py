__author__ = "Hidde T. Jense, Marc Vina Bertran"
__version__ = "0.0.1"

try:
    from .camspec_npipe_lite import planck_Camspec_NPIPE_lite  # noqa: F401

    def get_cobaya_class():
        return planck_Camspec_NPIPE_lite
except ImportError:
    pass
