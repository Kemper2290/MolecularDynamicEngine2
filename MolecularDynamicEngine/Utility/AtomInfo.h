
#ifndef ATOMINFO_H
#define ATOMINFO_H

#include <string>
#include <vector>

struct AtomInfo
{
    int atom_index1;
    int atom_index2;
    std::string atom1_name;
    std::string atom2_name;
    float pair_distance;
};

struct VDWInfo
{
    int atomic_number;
    std::string atomic_symbol;
    std::string atom_name;
    float vdw_radius;
};

struct BondInfo
{
    AtomInfo atom_info;
    float atom1_vdw_radius;
    float atom2_vdw_radius;
    int bond_status; // 1 is bonded, 0 is no bond

};





#endif
