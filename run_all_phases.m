%% Master Runner: Liquid Rocket Engine Design Project (Phases 1-3)
% Runs Phase 1 (Performance Budget), Phase 2 (Propellant Selection & Tank Sizing),
% and Phase 3 (Engine Sizing, Loop Closure & Thrust Chamber Cross-Section) in order.
%
% Theory & Equations: Sutton, Biblarz, & Morehart,
%   Rocket Propulsion Elements, 10th Edition (ISBN 978-1-394-18721-8)

clc; clear; close all;

fprintf('======================================================================\n');
fprintf('  LIQUID ROCKET ENGINE DESIGN PROJECT — FULL MATLAB PIPELINE (PH 1-3)\n');
fprintf('======================================================================\n\n');

fprintf('>>> Running Phase 1: Mission & Performance Budget...\n');
phase1_performance_budget;

fprintf('\n>>> Running Phase 2: Propellant Selection & Tank Sizing...\n');
phase2_propellant_selection;

fprintf('\n>>> Running Phase 3: Integration, Sizing & Loop Closure...\n');
phase3_integration_and_sizing;

fprintf('\n======================================================================\n');
fprintf('  ALL PHASES COMPLETE. CSV tables and PNG figures saved.\n');
fprintf('======================================================================\n');
