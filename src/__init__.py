from chimerax.core.toolshed import BundleAPI


class MutTileAPI(BundleAPI):
    api_version = 1

    @staticmethod
    def register_command(bi, ci, logger):
        from .cmd import register_commands
        register_commands(logger)

    @staticmethod
    def start_tool(session, bi, ti):
        from .tool import MutTileTool
        from chimerax.core.tools import get_singleton
        return get_singleton(session, MutTileTool, ti.name, display=True)


bundle_api = MutTileAPI()
