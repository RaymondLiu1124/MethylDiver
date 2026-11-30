MethylDiver documentation
=========================

MethylDiver calculates methylation level, normalized pattern entropy, and
Epiallele distance from long-read modBAMs. This guide describes version 3.0.1.

Use ``stats`` for reusable per-sample counts, ``discover`` to compare samples,
and ``cluster fit/apply/compare`` for individual read groups.
The original ``single``, ``compare`` and ``read`` commands are also available.
Units contain three consecutive reference
CpGs by default; ``--N`` supports 1–10.

.. toctree::
   :maxdepth: 2
   :caption: User guide

   installation
   concepts
   stats
   modifications
   compare
   single
   regions
   discover
   cluster
   commands
   reading
   examples
   methods
   python-api
   development

`Software repository <https://github.com/RaymondLiu1124/MethylDiver>`_ |
`Release notes <https://github.com/RaymondLiu1124/MethylDiver/blob/main/CHANGELOG.md>`_
