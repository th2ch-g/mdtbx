from mdtbx.logger import generate_logger, print_panel


def test_a_redirected_log_is_plain_and_keeps_long_paths(capsys):
    path = "/data/" + "long-directory-name/" * 12 + "file.xtc"
    logger = generate_logger("test_logger")
    logger.info(path)
    logger.warning("check this")
    captured = capsys.readouterr()
    assert captured.out == ""
    assert path in captured.err
    assert "WARNING  check this" in captured.err
    assert "\x1b" not in captured.err


def test_panel_lists_values_and_skips_empty_ones(capsys):
    print_panel("title", {"ion_conc": 0.15000000001, "none": None}, style="green")
    captured = capsys.readouterr().err
    assert "ion_conc" in captured
    assert "0.15 " in captured
    assert "none" not in captured
