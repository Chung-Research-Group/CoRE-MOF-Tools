.. title:: CoRE MOF Tools

.. raw:: html

   <section class="coremof-hero">
     <div class="coremof-hero__content">
       <div class="coremof-hero__topline">
         <span class="coremof-eyebrow">OPEN TOOLS FOR REPRODUCIBLE MOF RESEARCH</span>
         <span class="coremof-hero__label">Python 3.9–3.11</span>
       </div>
       <h1>Research-ready MOF workflows, from structure to prediction.</h1>
       <p>
         Access curated CoRE MOF data, standardize crystal structures, compute
         scientific descriptors, and run validated prediction workflows through
         one documented Python interface.
       </p>
       <div class="coremof-actions">
         <a class="coremof-button coremof-button--primary" href="installation.html">Get started</a>
         <a class="coremof-button coremof-button--secondary" href="quickstart.html">View the quick start</a>
       </div>
       <div class="coremof-meta" aria-label="Project strengths">
         <span>Curated data</span>
         <span>Reproducible analysis</span>
         <span>Validated prediction</span>
       </div>
     </div>
     <div class="coremof-hero__brand" aria-hidden="true">
       <img src="_static/coremof-logo.png" alt="">
     </div>
   </section>

.. raw:: html

   <h2 id="workflows">One toolkit, five connected workflows</h2>

Move from source data to analysis without stitching together undocumented
scripts. Each workflow has explicit requirements, predictable outputs, and
troubleshooting guidance.

.. grid:: 1 2 2 2
   :gutter: 3
   :class-container: coremof-capability-grid

   .. grid-item-card:: Database access
      :link: quickstart
      :link-type: doc
      :class-card: coremof-card

      Query CoRE MOF records, inspect metadata, and retrieve associated
      adsorption data with clear dataset validation.

      +++
      **Start with:** ``information()``

   .. grid-item-card:: Curation & validation
      :link: features
      :link-type: doc
      :class-card: coremof-card

      Standardize CIFs, preserve ion information, and run structural checks
      before downstream calculations.

      +++
      **Outputs:** curated CIF + JSON report

   .. grid-item-card:: Geometry & descriptors
      :link: features
      :link-type: doc
      :class-card: coremof-card

      Calculate pore geometry, topology, open metal sites, and RAC descriptors
      through documented interfaces.

      +++
      **Integrates:** Zeo++, CrystalNets, molSimplify

   .. grid-item-card:: Property prediction
      :link: features
      :link-type: doc
      :class-card: coremof-card

      Apply packaged or repository-hosted models for stability, charge, and
      heat-capacity workflows.

      +++
      **Includes:** ensemble uncertainty summaries

   .. grid-item-card:: Classification & dataset splits
      :link: splitting
      :link-type: doc
      :class-card: coremof-card

      Join external targets to current features, recompute strict 3-, 4-, or
      5-checker labels, and create deterministic parent-aware partitions.

      +++
      **Main policy:** RAC5 > MOFid v2 > MOFid v1

.. raw:: html

   <h2 id="getting-started">Start with a healthy environment</h2>

Install in an isolated environment, then use the built-in diagnostic to see
which optional scientific components are available.

.. grid:: 1 1 2 2
   :gutter: 4
   :class-container: coremof-start-grid

   .. grid-item::

      .. code-block:: bash
         :caption: Terminal

         conda create -n coremof python=3.11
         conda activate coremof
         python -m pip install /path/to/audited/CoRE-MOF-Tools
         coremof doctor

   .. grid-item::

      .. raw:: html

         <div class="coremof-checklist">
           <div><strong>1</strong><span><b>Install the base package</b><small>Release classification, splitting, and diagnostics need no scientific stack; use <code>[full]</code> for historical calculation features.</small></span></div>
           <div><strong>2</strong><span><b>Run <code>coremof doctor</code></b><small>See feature availability and actionable setup guidance.</small></span></div>
           <div><strong>3</strong><span><b>Choose a workflow</b><small>Follow examples with documented units, outputs, and dependencies.</small></span></div>
         </div>

.. button-ref:: installation
   :ref-type: doc
   :color: primary
   :expand:

   Read the complete installation guide

.. raw:: html

   <h2 id="research-workflows">Built for real scientific workflows</h2>

.. grid:: 1 1 3 3
   :gutter: 3

   .. grid-item::
      :class: coremof-principle

      **Safer execution**

      External programs run without shell interpolation and use isolated
      temporary files for concurrent workloads.

   .. grid-item::
      :class: coremof-principle

      **Optional by design**

      Missing licensed or specialist software produces feature-specific,
      actionable errors instead of breaking unrelated imports.

   .. grid-item::
      :class: coremof-principle

      **Traceable results**

      Units, scientific parameters, model requirements, and generated files are
      documented where researchers need them.

.. note::

   Use the audited ``0.4.0.dev0`` source checkpoint or wheel described in
   :doc:`installation`; the hosted site and stable PyPI package may describe
   earlier published versions. Follow the guides in the matching source tree.
   CSD retrieval requires the user's licensed CSD provider.
   Reading checker results requires no checker engine or CCDC installation;
   external-checker execution interfaces provide migration notices only. New
   checker calculations require the original software obtained separately.
   Zeo++ and MOFid are external programs. Historical predictors require
   separately obtained, authorized model assets.

.. toctree::
   :maxdepth: 2
   :caption: User guide
   :hidden:

   installation
   quickstart
   retrieval
   csd_access
   database_access
   release_exports
   target_supplements
   frozen_assignment_replay
   release_mofid_replay
   release_racs_replay
   release_topology_replay
   release_zeopp_replay
   release_curation_replay
   cod_curation_replay
   release_oms_replay
   release_checkers_replay
   release_setc_replay
   release_mosaec_replay
   release_mofclassifier_replay
   historical_stability
   splitting
   target_first_benchmark
   research_workflows
   features
   troubleshooting
   references

.. toctree::
   :maxdepth: 2
   :caption: API reference
   :hidden:

   CoREMOF

.. raw:: html

   <h2 id="project-resources">Project resources</h2>

.. grid:: 1 2 3 3
   :gutter: 2

   .. grid-item-card:: Source code
      :link: https://github.com/Chung-Research-Group/CoRE-MOF-Tools
      :link-type: url
      :class-card: coremof-resource

      Browse releases, implementation details, and contribution guidance.

   .. grid-item-card:: CoRE MOF database
      :link: https://mof-db.pusan.ac.kr/
      :link-type: url
      :class-card: coremof-resource

      Explore the associated database and web application.

   .. grid-item-card:: Report a problem
      :link: https://github.com/Chung-Research-Group/CoRE-MOF-Tools/issues
      :link-type: url
      :class-card: coremof-resource

      Submit a reproducible issue using the project template.

Indices: :ref:`genindex` · :ref:`modindex` · :ref:`search`
