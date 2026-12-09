from importlib.resources import files


def test_gui_package_resources_are_present():
    gui = files("beamdesign.gui")

    assert gui.joinpath("library_groups.json").is_file()
    assert gui.joinpath("static", "index.html").is_file()
