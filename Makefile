.PHONY: install fast full test examples amp gallery manifest backends studio renders figures boundary tools desktop-entry clean
install:
	python -m pip install -e '.[all,test]'
fast:
	PYTHONPATH=src python scripts/run_full_research.py --fast
full:
	PYTHONPATH=src python scripts/run_full_research.py
amp:
	PYTHONPATH=src python scripts/run_amplituhedron_sweep.py

gallery:
	PYTHONPATH=src python scripts/make_gallery.py
manifest:
	PYTHONPATH=src python scripts/build_manifest.py
backends:
	PYTHONPATH=src python scripts/backend_report.py
studio:
	PYTHONPATH=src python -m geocusp.studio
renders:
	PYTHONPATH=src python -m geocusp.render all --backend matplotlib --backend plotly --backend paraview --backend blender
figures:
	PYTHONPATH=src python scripts/make_gate6_figures.py --html
boundary:
	PYTHONPATH=src python -m geocusp.solver boundary
tools:
	PYTHONPATH=src python -m geocusp.render tools
desktop-entry:
	PYTHONPATH=src python scripts/install_desktop_entry.py

test:
	PYTHONPATH=src pytest -q
examples:
	PYTHONPATH=src python -m examples.run_suite
clean:
	find . -type d -name '__pycache__' -prune -exec rm -rf {} +
