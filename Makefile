PYTHON ?= $(shell command -v python3 2>/dev/null || command -v python)

.PHONY: setup pipeline dashboard

setup:
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -r requirements.txt

pipeline:
	$(PYTHON) pipeline.py

dashboard:
	$(PYTHON) -m streamlit run dashboard/app.py --server.address 0.0.0.0 --server.port 8501
