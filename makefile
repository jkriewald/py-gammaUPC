# -------- CONFIG --------
PYTHON := python3
BUILD_DIR := builddir

# -------- TARGETS --------

.PHONY: all setup build install develop clean rebuild distclean test

# Default target
all: build

# Configure meson (only needed once or after distclean)
setup:
	@echo "==> Meson setup"
	meson setup $(BUILD_DIR) --wipe

# Compile everything
build:
	@echo "==> Meson compile"
	meson compile -C $(BUILD_DIR)

# Install into current Python env
install:
	@echo "==> Installing package"
	meson install -C $(BUILD_DIR)

# Editable install (recommended for dev)
develop:
	@echo "==> Editable install"
	$(PYTHON) -m pip install -e .

# Run tests (you can customize)
test:
	@echo "==> Running tests"
	$(PYTHON) -c "import gammaupc; print('Import OK')"

# Clean build artifacts but keep setup
clean:
	@echo "==> Cleaning build artifacts"
	meson compile -C $(BUILD_DIR) --clean

# Full rebuild (what you want most of the time)
rebuild: clean build

# Nuclear option: remove everything
distclean:
	@echo "==> Removing build directory"
	rm -rf $(BUILD_DIR)
	rm -rf *.egg-info
	rm -rf src/gammaupc/*.so
	rm -rf src/gammaupc/*.pyd
	rm -rf src/gammaupc/*.dylib