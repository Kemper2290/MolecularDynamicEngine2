#ifndef UTILITYFUNCTIONS_h
#define UTILITYFUNCTIONS_h

#include <string>
#include <iostream>
#include <fstream>
#include <vector>
#include <variant>
#include <chrono>
#include <random>
#include <cmath>
#include "../PDB_Input/pdbreader.h"
#include "AtomInfo.h"


// =====================================================
//              Printing Section                            // might be spread out in other sections depending on relevance, search for Print2DVec
// =====================================================

template <typename T>
void Print1DVec(T vec);

template <typename T>
void Print2DVec(T vec);

template <typename T>
void Print2DVec(std::vector<std::pair< T,std::string>> vec);

template <typename T>
void Print2DVec(std::vector<std::pair< std::string,T>> vec);

void Print2DVec(std::vector<AtomInfo> vec);


/////////////////////////////////////////////////////////


float CalcDist3d(float x1, float y1, float z1, float x2, float y2, float z2);

float PBCCalcDist3d(float x1, float y1, float z1, float x2, float y2, float z2, float box_length);

std::vector<float> Gen_Velocity(std::vector<std::vector<float>> pdb2gmx_coord_input,
                                                float mass_input,
                                                float temp_k);

void Plot_Trajectory(std::vector<std::vector<float>> trajectory_input,float delay,float xlim,float ylim);

void Plot2D(std::vector<std::vector<float>> trajectory_input,float delay, float xlim,float ylim);

//std::vector<float> ApplyPeriodicBoundaryConditions(std::vector<float> old_position_input,float box_lenght);
//std::vector<float> new_pbc_atom_position;

std::vector<std::vector<float>> CreateAtomCluster(float space, float gridsize = 3);

std::vector<float> MIC_2DTrajectory(std::vector<float>& position_inp, float box_size_inp);

void trajectory_output(std::vector<std::vector<float>> trajectory_input,std::string filename);

// ======================================================================
//                  File reading section
// =======================================================================



void Print2DVec(std::vector<VDWInfo> vec);

std::vector<VDWInfo> ReadVDWFile(std::string filename);

void Print2DVec(std::vector<BondInfo> vec);


std::string ToLower(std::string input);

std::string RemoveWhitespace(std::string);












#endif