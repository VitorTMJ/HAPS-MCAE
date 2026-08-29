# HAPS Balloon–Capsule Numerical Model

Numerical model developed for the course
ESAE004-23 – Métodos Computacionais para Análise Estrutural,
Universidade Federal do ABC (UFABC), 2026.

## Authors

- Bruno Henrique Sousa
- Guilherme de Freitas Silva
- Ianna Eduarda Pompeu Mudo Ferreira
- Vitor Hugo da Rocha Fideles - this particular code was exclusively developed by this author

## Description

This repository contains the MATLAB implementation used to model
the ascent and lateral positioning of a stratospheric HAPS
balloon–capsule system.

The model includes:

- Standard-atmosphere variation with altitude;
- Helium expansion;
- Balloon and capsule aerodynamic drag;
- Reynolds-dependent capsule drag coefficient;
- Vertical ascent solved using fourth-order Runge–Kutta (RK4);
- Cable tension calculation;
- Horizontal motion under stratospheric wind;
- Jet-thrust sizing using the bisection method;
- Time-step independence analysis.

## Requirements

- MATLAB
- No additional toolboxes required

## Running the model

Run:

MCAE_Balao_Estratosferico_RK4.m

The script automatically performs the time-step convergence analysis
and generates the main plots used in the report.

## Numerical methods

The equations of motion are integrated using a fixed-step classical
fourth-order Runge–Kutta method.

The lateral repositioning thrust is obtained through a bisection
search, with a complete RK4 trajectory calculated for each candidate
thrust.

## Academic context

Final project for ESAE004-23 – Métodos Computacionais para Análise
Estrutural, Universidade Federal do ABC, 2026.

