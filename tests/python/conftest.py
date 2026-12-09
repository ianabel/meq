"""The Python suites' pytest configuration: the `long` marker, which
tests/CMakeLists.txt runs as a test of its own with ctest's `long` label."""


def pytest_configure(config):
    config.addinivalue_line("markers", "long: a case run apart from its file's others, under ctest's long label")
