import sys

from metomi.rose.config import ConfigNode
from metomi.rose.upgrade import MacroUpgrade  # noqa: F401

from .version32_33 import *


class UpgradeError(Exception):
    """Exception created when an upgrade fails."""

    def __init__(self, msg):
        self.msg = msg

    def __repr__(self):
        sys.tracebacklimit = 0
        return self.msg

    __str__ = __repr__


"""
Copy this template and complete to add your macro

class vnXX_txxx(MacroUpgrade):
    # Upgrade macro for <TICKET> by <Author>

    BEFORE_TAG = "vnX.X"
    AFTER_TAG = "vnX.X_txxx"

    def upgrade(self, config, meta_config=None):
        # Add settings
        return config, self.reports
"""


class vn33_t107(MacroUpgrade):
    """Upgrade macro for ticket #107 by Matthew Walker."""

    BEFORE_TAG = "vn3.3"
    AFTER_TAG = "vn3.3_t107"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/lfric-gungho_model
        # Tile settings are no longer triggered by inner_halo_tiles, and
        # prepartitioned meshes only ignore the runtime partitioner settings,
        # so tile settings are also available to prepartitioned meshes
        if config.get(["namelist:partitioning"]) is not None:
            prepartitioned = self.get_setting_value(
                config, ["namelist:base_mesh", "prepartitioned"]
            )
            if prepartitioned == ".true.":
                self.enable_setting(config, ["namelist:partitioning"])
                for option in [
                    "generate_inner_halos",
                    "panel_decomposition",
                    "panel_xproc",
                    "panel_yproc",
                    "partitioner",
                ]:
                    self.ignore_setting(
                        config,
                        ["namelist:partitioning", option],
                        state=ConfigNode.STATE_SYST_IGNORED,
                    )
            for option in ["inner_halo_tiles", "tile_size_x", "tile_size_y"]:
                self.enable_setting(config, ["namelist:partitioning", option])
        return config, self.reports
