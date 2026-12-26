# Run from the repository root. Fragments live under papers/sections/ and papers/quadric/.
@default_files = ('papers/elliptic-logcy.tex', 'papers/elliptic-logcy-mirror.tex', 'papers/nodal-cycles.tex', 'papers/quadric-torelli.tex', 'papers/symplectic-lines.tex');

# Resolve \input and bibliography paths from each main document's directory.
$do_cd = 1;
$pdf_mode = 4;  # LuaLaTeX
$lualatex = 'lualatex -synctex=1 -interaction=nonstopmode -halt-on-error -file-line-error %O %S';
$bibtex_use = 2;

# With main documents in papers/ and $do_cd=1, this is the repository's build/.
$out_dir = '../build';

# Keep SyncTeX beside the PDF for the editor's forward and inverse search.
# Do not enable continuous preview (-pvc); VS Code can build when saving.
