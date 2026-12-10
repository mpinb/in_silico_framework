# Mechanisms

This directory contains the NEURON mechanisms that describe the dynamics of ion channels, synapses, and calcium buffers.

These need to be compiled on your system, which usually happens during configuration.
After compilation, the compiled mechanisms are stored in an architecture-specific directory under `config/user/mechanisms/*/<arch>`.
The compiled mechanisms are then loaded by importing `Interface` or the `mechanisms` package.

The default mechanisms used in ISF are located in the following subfolders:

- `channels/`: ion channels and calcium dynamics of the L5PT models (Hay et al.)
- `netcon/`: synapse and event mechanisms used in network simulations

See the documentation of the `mechanisms` package for more details on compiling and loading mechanisms.
