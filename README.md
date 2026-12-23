# A coupled determinant model of the Links--Gould invariant
**Authors:** Matthew Harper, Ben-Michael Kohli

This repository provides the official Python implementation of the paper \
[A coupled determinant model of the Links--Gould invariant](https://arxiv.org/abs/2610.18803).

## Repository Description

We provide a script for computing the Links--Gould polynomial (LG) of a link from a planar diagram (PD) code in the variables $$(t_0,t_1)$$ using a coupled determinant model. This script was used to compute the Links--Gould polynomials at [KnotInfo](https://knotinfo.org/) and [LinkInfo](https://knotinfo.org/linkinfo/search-general.php).

## Scripts

When the `LG_Det.py` Python program file is run it prompts the user for a PD code, for example `[[1,5,2,4],[3,1,4,6],[5,3,6,2]]` is the PD code of the right-handed trefoil, and outputs the Links--Gould polynomial and the time to compute it. The script computes two $$c\times c$$ matrices $$T^a_{\mathrm{II}}(x)$$ and $$T^b_{\mathrm{II}}(y)$$ in $$c$$ variables associated to the diagram. It computes the determinants where a common row/column label is deleted from $$1-T^a_{\mathrm{II}}(x)$$ and $$1-T^b_{\mathrm{II}}(y)$$, then applies the expectation map to the product of determinants to compute the Links--Gould polynomial. 

The labels in the PD code do not need to be indexed from $$1$$ to $$2c$$. 

The script defines a `PDLink` class which determines properties of the diagram such as the number of components, signs of crossings, and the root outgoing under-crossing for each edge. The Links--Gould polynomial is computed in this class with the function `LG(self)`. This class can be imported without executing the script.

## Citation
If you use this script in your research, please cite the publication.

```bibtex
@misc{HK-LG-det,
  title = {A coupled determinant model of the Links--Gould invariant},
  author = {Harper, Matthew and Kohli, Ben-Michael},
  note = {\href{https://arxiv.org/abs/2610.18803}{arXiv:2610.18803}},
}
```
## Acknowledgments
BK wishes to thank Guillaume Tahar for the discussions they had a few years ago on the Kauffman-Saleur model, which were a source of inspiration for this work, and Emmanuel Wagner for pointing this model out many years ago. The authors thank Micah Chrisman, David Cimasoni, and Livio Ferretti for interesting conversations. MH was partially supported through the NSF-RTG grant \#DMS-2135960. The work of BMK was partially supported by the SNSF research program NCCR The Mathematics of Physics (SwissMAP), and the SNSF grant no. 200021-232258.
