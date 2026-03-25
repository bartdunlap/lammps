.. index:: compute rdf/velocity

compute rdf/velocity command
============================

Syntax
""""""

.. code-block:: LAMMPS

   compute ID group-ID rdf/velocity Nbin_r Nbin_v vmax itype1 jtype1 itype2 jtype2 ... keyword/value ...

* ID, group-ID are documented in :doc:`compute <compute>` command
* rdf/velocity = style name of this compute command
* Nbin_r = number of radial distance bins
* Nbin_v = number of speed bins
* vmax = speed scale for velocity binning (velocity units)
* itypeN = central atom type for Nth histogram (integer, type label, or asterisk form)
* jtypeN = distribution atom type for Nth histogram (integer, type label, or asterisk form)
* zero or more keyword/value pairs may be appended
* keyword = *cutoff*

  .. parsed-literal::

       *cutoff* value = Rcut
         Rcut = cutoff distance for RDF computation (distance units)

Examples
""""""""

.. code-block:: LAMMPS

   comm_modify vel yes
   compute 1 all rdf/velocity 50 20 3.0
   compute 1 all rdf/velocity 50 20 3.0 1 1
   compute 1 all rdf/velocity 50 30 5.0 1 2 2 1 cutoff 6.0
   fix 1 all ave/time 100 10 1000 c_1[*] file rdfv.dat mode vector

Description
"""""""""""

Define a computation that calculates a velocity-dependent radial
distribution function :math:`g(r \mid |v|)` for a group of particles.
This is a conditional RDF that shows how the local pair structure varies
with the central atom's speed.  For each pair of atoms, the pair is
binned by both the pairwise distance *r* and the speed :math:`|v_i|` of
the central atom *i*.  Each velocity slice is an independently
normalized RDF.

This compute is designed for studying velocity-dependent screening
effects in plasmas.  At thermal equilibrium all velocity slices should
collapse to the standard :math:`g(r)`.  Deviations from this indicate
that the local structure depends on how fast an atom is moving, which
is characteristic of dynamic screening.

The *Nbin_r* argument sets the number of radial bins.  Radial bins are
uniform in width from 0.0 to the maximum force cutoff defined by the
:doc:`pair_style <pair_style>` command or the cutoff distance *Rcut*
specified via the *cutoff* keyword.

The *Nbin_v* argument sets the number of speed bins.  The first
*Nbin_v* - 1 bins have uniform width *vmax* / *Nbin_v*, spanning the
range :math:`[0, v_\text{max})`.  The last bin is an overflow bin that
collects all atoms with speed :math:`\ge v_\text{max} - \Delta v`.
This ensures that no pairs are silently discarded, and that summing
the velocity slices (weighted by their central atom populations) exactly
recovers the standard :math:`g(r)`.

The *vmax* argument sets the speed scale for binning in the current
velocity :doc:`units <units>`.  It should be chosen large enough to
capture the relevant part of the speed distribution (e.g.,
:math:`v_\text{max} \sim 3\text{--}4 \sqrt{k_B T / m}` for the
thermal speed).

The *itypeN* and *jtypeN* arguments are optional and follow the same
syntax as :doc:`compute rdf <compute_rdf>`.  If no pairs are listed,
a single histogram is computed for all atom types.  If one or more
pairs are listed, a separate histogram is generated for each pair.

.. note::

   Unlike :doc:`compute rdf <compute_rdf>`, this compute does NOT
   canonicalize the pair order.  The first type in each pair is always
   the **central** atom whose speed is binned.  Thus ``1 2`` and
   ``2 1`` produce different histograms (type-1-centered vs
   type-2-centered).

.. note::

   For explicitly specified type pairs, the itype and jtype ranges
   must not partially overlap.  Non-overlapping ranges (e.g., ``1 2``)
   and fully identical ranges (e.g., ``1 1``) are allowed.  The
   default all-types case is always allowed.  Partial overlap (e.g.,
   ``1*3 2*4``) is not supported and will produce an error.

This compute requires ghost atom velocities to be communicated.  You
must add ``comm_modify vel yes`` to your input script before defining
this compute.

The :math:`g(r \mid |v|)` value for a bin is calculated from the
histogram count by normalizing with the shell volume, the effective
number density of distribution atoms (j-type), and the number of
central atoms (i-type) in that speed bin:

.. math::

   g(r \mid |v|) = \frac{\text{count}(r, v)}{V_\text{shell}\;\rho_j\;N_i(v)}

where :math:`V_\text{shell}` is the volume of the radial shell,
:math:`\rho_j` is the effective number density of j-type atoms
(corrected for self-pairing), and :math:`N_i(v)` is the number of
i-type central atoms in the speed bin.

A conditional coordination number :math:`\text{coord}(r \mid |v|)` is
also calculated for each velocity slice, accumulated independently
over radial bins within that slice.

The simplest way to output results is with :doc:`fix ave/time <fix_ave_time>`:

.. code-block:: LAMMPS

   comm_modify vel yes
   compute myRDFV all rdf/velocity 50 20 3.0
   fix 1 all ave/time 100 1 100 c_myRDFV[*] file rdfv.dat mode vector

.. versionadded:: TBD

Output info
"""""""""""

This compute calculates a global array in which the number of rows is
*Nbin_r* :math:`\times` *Nbin_v* and the number of columns is
:math:`2 + 2 N_\text{pairs}`.  The first column contains the radial
bin center.  The second column contains the nominal speed bin center
(for the overflow bin, this is the center of its finite portion).
Each successive pair of columns contains :math:`g(r \mid |v|)` and
:math:`\text{coord}(r \mid |v|)` for a specific *itypeN* versus
*jtypeN* interaction.

Rows are ordered with radial bins varying slowly and velocity bins
varying fast: row index = *ibin_r* :math:`\times` *Nbin_v* + *ibin_v*.

The array values calculated by this compute are all "intensive".

The first column of array values will be in distance
:doc:`units <units>`.  The second column will be in velocity
:doc:`units <units>`.  The :math:`g(r \mid |v|)` columns are
normalized numbers :math:`\ge 0`.  The coordination number columns
are also :math:`\ge 0`.

Restrictions
""""""""""""

This compute is part of the EXTRA-COMPUTE package.  It is only
enabled if LAMMPS was built with that package.  See the
:doc:`Build package <Build_package>` page for more info.

This compute requires ``comm_modify vel yes`` to communicate ghost
atom velocities.

The same cutoff restrictions as :doc:`compute rdf <compute_rdf>` apply.

Related commands
""""""""""""""""

:doc:`compute rdf <compute_rdf>`, :doc:`compute adf <compute_adf>`,
:doc:`fix ave/time <fix_ave_time>`, :doc:`comm_modify <comm_modify>`

Default
"""""""

The keyword defaults are cutoff = 0.0 (use the pairwise force cutoff).
