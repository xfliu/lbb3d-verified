def pytest_configure(config):
    config.addinivalue_line('markers', 'medium: build-only runs with coarse pieces (a few minutes each on 8 cores)')
    config.addinivalue_line('markers', 'slow: complete one-class verification (about 2 h on 8 cores); also needs LBB_SLOW=1')
