"""ChemSpace: closed-loop computational discovery for astrochemistry.

A self-driving laboratory where the experiments are calculations and the
measurements come from telescopes. See ``chemspace-programme.md`` Section 2.

Loop components and the modules that implement them:

- Model ............ ``species``, ``network``, ``environment``, ``kinetics``
- Measurement ...... ``observations``
- Judge ............ ``judge``
- Decision policy .. ``sensitivity``, ``policy``
- Experiments ...... ``policy.ExperimentProposal`` (executed by people or tools, then recorded)
- Memory ........... ``library``
- Orchestration .... ``loop``
"""

__version__ = "0.1.0"
