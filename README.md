# AAV-Docking-Benchmark
A workflow to document and ask the question: Can molecular docking algorithms reliably identify biologically relevant glycan-binding sites and distinguish genuine molecular recognition from energetically favorable but biologically incorrect interactions?


![AAV Docking Benchmark Overview](images/01_project_banner.png)

Current progress
An initial AAV9 study compares two pocket-detection approaches across different receptor representations. Both methods identify candidate regions associated with the known glycan-binding site, while candidate rankings depend on structural context. One approach was also evaluated under two prediction configurations.


![AAV9 Pocket Prediction Results](images/02_public_results_matrix.png)

Interpretation: The figure uses broad rank bands rather than exact ranks or coordinates. Site association is defined through experimentally implicated binding-region residues. It is a preliminary proxy for recovery, not validation against experimentally modeled ligand coordinates. The three candidate regions are symmetry-related copies of one site architecture, not independent biological replicates.
Roadmap


![Research Progress](images/03_project_progress.png)

Current priorities are to validate predictions against experimentally bound glycan coordinates, standardize comparison metrics, and extend the benchmark to independent complexes.
