# A coupled determinant model of the Links--Gould invariant
**Authors:** Matthew Harper, Ben-Michael Kohli

This repository provides the official Python implementation of the paper \
[A coupled determinant model of the Links--Gould invariant](https://arxiv.org/abs/2610.18803).

## Repository Description

We provide a script for computing the Links--Gould polynomial (LG) of a link from a planar diagram (PD) code in the variables $$(t_0,t_1)$$ using a coupled determinant model. This script was used to compute the Links--Gould polynomials at [KnotInfo](https://knotinfo.org/) and [LinkInfo](https://knotinfo.org/linkinfo/search-general.php).

## Scripts

The `LG_Det.py` Python program file prompts the user for a PD code, for example [[1,5,2,4],[3,1,4,6],[5,3,6,2]] is the PD code of the right-handed trefoil, and outputs the Links--Gould polynomial and the time to compute it. The scripts computes two $$c\times c$$ matrices $$T^a_{\mathrm{II}}(x)$$ and $$T^b_{\mathrm{II}}(y)$$ in $$c$$ variables associated to the diagram. It then computes the determinant where a common row/column is deleted from $$1-T^a_{\mathrm{II}}(x)$$ and $$1-T^b_{\mathrm{II}}(y)$$ and applied the expectation map to the product of determinants to compute the Links--Gould polynomial.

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
BK wishes to thank Guillaume Tahar for the discussions they had a few years ago on the Kauffman-Saleur model, which were a source of inspiration for this work, and Emmanuel Wagner for pointing this model out many years ago. The authors thank Micah Chrisman, David Cimasoni, and Livio Ferretti for interesting conversations. MH was partially supported through the NSF-RTG grant \#DMS-2135960.
