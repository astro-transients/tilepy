=================
Command line tool
=================

Installing |tilepy| provides the ``Tiling_Observations`` command, which computes
a tiling schedule from a sky localization map and one configuration file per
observatory.

.. code-block:: bash

   Tiling_Observations -h


One observatory
===============

.. code-block:: bash

   Tiling_Observations \
       -skymap https://gracedb.ligo.org/api/superevents/S190728q/files/GW190728_064510_PublicationSamples_flattened.fits.gz,0 \
       -time "2023-07-27 08:30:10" \
       -cfg examples/config/FollowupParameters_LST.ini \
       -o ./output

The ``-cfg`` option is mandatory. With a single configuration file, the schedule
is computed with :func:`~tilepy.include.ObservationScheduler.GetSchedule`.


Several observatories
=====================

To compute a coordinated schedule for several observatories, give one
configuration file per observatory:

.. code-block:: bash

   Tiling_Observations \
       -skymap https://gracedb.ligo.org/api/superevents/S190728q/files/GW190728_064510_PublicationSamples_flattened.fits.gz,0 \
       -time "2023-07-27 08:30:10" \
       -cfg examples/config/FollowupParameters_LST.ini examples/config/FollowupParameters_MAGIC.ini \
       -o ./output

The files can also be given by repeating the option
(``-cfg LST.ini -cfg MAGIC.ini``). With more than one configuration file, or
with a single one whose ``base`` is ``space`` or ``grid``, the schedule is
computed with
:func:`~tilepy.include.ObservationScheduler.GetUniversalSchedule`. The other
command line options (sky map, time, input and output paths, already observed
tiles, ...) are shared by all observatories.


From python
===========

The same entry point is available as a function. It takes either a single
:class:`~tilepy.include.CampaignDefinition.ObservationParameters` or a list of
them, and returns 0 on success and 1 if an error occurred:

.. code-block:: python

   from tilepy.scripts import Tiling_Observations

   return_code = Tiling_Observations([obspar_lst, obspar_magic])
