Modeling Disordered Regions in a Multi-Chain Protein Complex
============================================================

.. start-description

The following example will walk you through building intrinsically disordered
regions on multiple chains of a protein complex using the Local Disordered
Region Sampling (LDRS ``ldrs`` subclient).

.. note::
    Please ensure all sequences are within the .FASTA file even for chains
    you are not interested in LDRS processing. This will help LDRS determine
    which chain to process.

    Please refer to ``D1D2.fasta`` for a formating example.

For this exercise, we will be constructing a combination of the three cases of
N-IDR, L-IDR, and C-IDR on both chain A and chain B of the crystal structure of the
D1D2 sub-complex from the human SNRNP core domain. Please enter the example 
:code:`example/complex_example` folder where you will find the complete set of
sequences: ``D1D2.fasta``, and a PDB of the complex from the
RCSB PDB ID 1B34: ``1B34.pdb``.

Steps from now will assume you're in the ``example/complex_example`` directory and
have already created your preferred reusable IDPConformerGenerator *database*.
For instructions on the database, please visit the previous exercise "A Real
Case Scenario".

Due to the automated process of multi-chain detection and building we can generate
a set of 10 structures with a single command::

    idpconfgen ldrs \
        -db <PATH TO DATABASE.JSON> \
        -seq D1D2.fasta \
        -nc 10 \
        -fld 1B34.pdb \
        --dloop-off \
        --dany \
        -of ./D1D2_ldrs_ANY_faspr \
        -n

The ``ldrs`` subclient with automatically detect the all IDRs and their corresponding
chains based on sequence similarity and mismatches in the primary sequence of the ``.fasta``
file and the PDB file of the folded domain. This command took approximately an hour on a
single workstation with 64 GB DDR4 RAM and 10 CPU threads (``-n 10``) clocked at 3.0 GHz.

To check your outputs against what is to be expected for this tutorial section. Please click
`here <https://www.dropbox.com/sh/6j9ahb4r2od45kh/AAAqPWyMoS9cZQiiaWQrpv7Ua?dl=0>`_
and download the archive named ``d1d2_complex_ldrs_example.zip``.

Custom secondary structure sampling (CSSS, ``-csss`` with ``--dloop-off``) can be used for the
IDRs of a complex as well. Because chain A and chain B have different sequences, the CSSS.JSON
file needs the residues of each chain under its chain ID in the template, with the residues
numbered from 1 along the sequence of that chain. With the ``makecsss`` subclient, write the
chain ID before the residues. For example, to sample only helices for residues 90-110 of chain A
and residues 5-20 of chain B::

    idpconfgen makecsss -cp 'A:90-110 H 1.0|B:5-20 H 1.0' -o d1d2_csss.json

    idpconfgen ldrs \
        -db <PATH TO DATABASE.JSON> \
        -seq D1D2.fasta \
        -nc 10 \
        -fld 1B34.pdb \
        --dloop-off \
        -csss d1d2_csss.json \
        -of ./D1D2_ldrs_CSSS_faspr \
        -n

If you have CheSPI or δ2D predictions for each chain, give the ``csssconv`` subclient the
prediction file of each chain and their chain IDs, in the same order::

    idpconfgen csssconv -d2D d2D_chainA.txt d2D_chainB.txt --chain A B -o d1d2_csss.json

CSSS.JSON files made for each chain can also be joined with ``makecsss``, giving the chain ID of
the files that do not have chains::

    idpconfgen makecsss -fc csss_chainA.json csss_chainB.json --chain A B -o d1d2_csss.json

Chains that are not in the file sample any secondary structure. A CSSS.JSON file without chain IDs
can be used when all the chains to build have the same sequence.

.. end-description
