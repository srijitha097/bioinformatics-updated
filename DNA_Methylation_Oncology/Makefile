export MPLCONFIGDIR := /tmp/mplonc
export OPENBLAS_NUM_THREADS := 1
.PHONY: all data pilot full report test
all: data pilot full report test
.NOTPARALLEL:
data:
	mkdir -p data/processed reports logs
	sh scripts/download.sh
	python src/acquire.py > logs/input 2>&1
pilot:
	python -u src/run.py --pilot > logs/pilot 2>&1
full:
	python -u src/run.py > logs/full 2>&1
report:
	python src/report.py
test:
	PYTHONPATH=src python -m unittest discover -s tests -v > logs/tests 2>&1 || (cat logs/tests && exit 1)
	cat logs/tests
