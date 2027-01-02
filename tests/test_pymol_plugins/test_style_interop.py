"""Importing the toolbox must leave separately installed renderers alone."""

import subprocess
import sys
import textwrap


def test_external_renderers_are_not_loaded_or_patched():
    script = textwrap.dedent(
        """
        import sys
        from types import ModuleType, SimpleNamespace
        import pymol2

        with pymol2.SingletonPyMOL():
            from pymol import cmd

            def unexpected(*args, **kwargs):
                raise AssertionError("A disabled renderer was called")

            readers = [
                ("blender_style_in_pymol.controller", "Manager", "_source"),
                ("chimerax_style_in_pymol.controller", None, "source_selection"),
                ("cuemol_style_in_pymol.source", None, "read"),
                ("molstar_style_in_pymol.source", None, "read"),
            ]
            originals = []
            for module_name, cls, name in readers:
                root = module_name.split(".")[0]
                package = sys.modules[root] = ModuleType(root)
                package.__init_plugin__ = unexpected
                setattr(package, root.removesuffix("_in_pymol"), unexpected)
                if root == "blender_style_in_pymol":
                    package.blender_load_oxdna = unexpected
                module = sys.modules[module_name] = ModuleType(module_name)
                owner = module
                if cls:
                    owner = SimpleNamespace()
                    setattr(module, cls, owner)
                setattr(owner, name, unexpected)
                originals.append((owner, name))

            import pymol_plugins

            for owner, name in originals:
                assert getattr(owner, name) is unexpected
            assert not any(name.endswith("_style") for name in pymol_plugins.__all__)
            assert "blender_load_oxdna" not in cmd.keyword
        """
    )
    subprocess.run([sys.executable, "-c", script], check=True, timeout=60)
