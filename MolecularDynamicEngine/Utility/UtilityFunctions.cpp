#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <variant>
#include <random>
#include <cmath>
#include "../matplotlibcpp.h"
#include "UtilityFunctions.h"
#include "../PDB_Input/pdbreader.h"
#include <algorithm>
#include <cctype>
#include <string>


template <typename T>
void Print1DVec(T vec)
{
    for (auto& element: vec)
    {
        std::cout << element << " ";
    }
    std::cout << std::endl;
}

template void Print1DVec<std::vector<float>>(std::vector<float>);
template void Print1DVec<std::vector<int>>(std::vector<int>);
template void Print1DVec<std::vector<std::string>>(std::vector<std::string>);

////////////////////////
template <typename T>
void Print2DVec(T vec)
{
    for (auto& row: vec)
    {
        for (auto& element: row)
        {
            std::cout << element << " ";
        }
        std::cout << std::endl;
    }
    std::cout << std::endl;
}


// Overloaded function for vectors of pairs
template <typename T>
void Print2DVec(std::vector<std::pair< T,std::string>> vec)
{
    for (auto& element : vec)
    {
        std::cout << element.first << " "
                  << element.second << '\n';
    }
}

template <typename T>
void Print2DVec(std::vector<std::pair<std::string, T>> vec)
{
    for (auto& element : vec)
    {
        std::cout << element.first << " "
                  << element.second << '\n';
    }
}

// Explicit instantiations
template void Print2DVec<std::vector<std::vector<float>>>(std::vector<std::vector<float>>);
template void Print2DVec<int>(std::vector<std::pair< int,std::string>>);
template void Print2DVec<int>(std::vector<std::pair<std::string,int>>);


void Print2DVec(std::vector<AtomInfo> vec)
{
    for (auto& row: vec)
    {
        std::cout << row.atom_index1 << " "
                  << row.atom_index2 << " "
                  << row.atom1_name << " "
                  << row.atom2_name << " "
                  << row.pair_distance << '\n';
    }

}

void Print2DVec(std::vector<VDWInfo> vec)
{
    for (auto& row:vec)
    {
        std::cout << row.atomic_number << " "
                  << row.atomic_symbol << " "
                  << row.atom_name << " "
                  << row.vdw_radius << '\n';
    }
}


void Print2DVec(std::vector<BondInfo> vec)
{
    for (auto& row:vec)
    {
        std::cout << row.atom_info.atom_index1 << " "
        << row.atom_info.atom_index2 << " "
        << row.atom_info.atom1_name << " "
        << row.atom_info.atom2_name << " "
        << row.atom_info.pair_distance << " "
        << row.atom1_vdw_radius << " "
        << row.atom2_vdw_radius << " "
        << row.bond_status << '\n';
    }
}


/////////////////////////////////////////////////
float CalcDist3d(float x1, float y1, float z1, float x2, float y2, float z2)
{   // dist = sqrt((x2-x1)^2 + (y2-y1)^2 + (z2-z1)^2)

    float dx = x2-x1;
    float dy = y2-y1;
    float dz = z2-z1;
    float r = std::sqrt((dx*dx) + (dy*dy) + (dz*dz));

    //std::cout << "r distance: " << r << std::endl;

    //return std::sqrt((dx*dx) + (dy*dy) + (dz*dz));
    return r;
}

float PBCCalcDist3d(float x1, float y1, float z1, float x2, float y2, float z2, float box_length)
{
    float dx = x1 - x2;
    dx -= box_length * std::round(dx/box_length);

    float dy = y1 - y2;
    dy -= box_length * std::round(dy/box_length);

    float dz = z1 - z2;
    dz -= box_length * std::round(dz/box_length);

    float r = std::sqrt((dx*dx) + (dy*dy) + (dz*dz));
    //std::cout << "pbc r distance: " << r << std::endl;
    return r;
}


std::vector<float> Gen_Velocity(std::vector<std::vector<float>> pdb2gmx_coord_input,
                                                float mass_input,
                                                float temp_k)
{
    std::cout << "====================================" << '\n';
    std::cout << " Beginning of Gen_velocity" << std::endl;
    std::cout << "====================================" << '\n';

    std::vector<float> last_row = pdb2gmx_coord_input.back();

    int N = (last_row.size()/3); // number of particles
    float T = 300.0; // temperature in kelvin
    float kB = 0.0083144621; // boltzmann constant in kJ/mol*k
    float mass = mass_input; // g/mol


    //standard deviation in nm/ps for random generation around mean
    float sigma = std::sqrt((kB * T) / mass);

    std::vector<float> vx(N), vy(N), vz(N);

    // generate generator
    std::mt19937 rng(42);
    std::normal_distribution<float> dist(0.0,sigma);

    // Generate Velocities
    for (int i = 0; i < N; ++i)
    {
        vx[i] = dist(rng);
        vy[i] = dist(rng);
        vz[i] = dist(rng);
    }

    //std::cout << "print vx " << std::endl;
    //Print1DVec(vx);

    //remove center-of-mass velocity
    float vx_com = 0.0, vy_com = 0.0, vz_com = 0.0;

    for (int i =0 ; i < N; ++i)
    {
        vx_com += vx[i];
        vy_com += vy[i];
        vz_com += vz[i];
    }

    vx_com /= N;
    vy_com /= N;
    vz_com /= N;

    //subtract com from vx to negate bulk momentum
    for (int i = 0; i < N; ++i)
    {
        vx[i] -=vx_com;
        vy[i] -=vy_com;
        vz[i] -=vz_com;
    }

    //compute current temperature for scaling since were taking a distribution that is randomly generate
    float kinetic = 0.0;
    for (int i = 0; i < N; ++i)
    {
        kinetic += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
    }

    float currentTemp = (mass * kinetic) / (3.0 * N * kB);

    // -- rescale velocities --
    float scale = std::sqrt(T / currentTemp);

    for (int i = 0; i < N; ++i)
    {
        vx[i] *= scale;
        vy[i] *= scale;
        vz[i] *= scale;
    }



    std::cout << " Vx,Vy,Vz after com removal and temp scale: " << std::endl;
    std::cout << "Vx: ";
    Print1DVec(vx);
    std::cout << "Vy: " ;
    Print1DVec(vy);
    std::cout << "Vz: " ;
    Print1DVec(vz);

    std::vector<float> gen_velocity_vecxyz;

    for (int i = 0; i < N; ++i)
    {
        gen_velocity_vecxyz.push_back(vx[i]);
        gen_velocity_vecxyz.push_back(vy[i]);
        gen_velocity_vecxyz.push_back(vz[i]);

    }

    Print1DVec(gen_velocity_vecxyz);
    std::cout << "====================================" << '\n';
    std::cout << " End of gen_Velocity" << std::endl;
    std::cout << "====================================" << '\n';
    return gen_velocity_vecxyz;
}


void Plot_Trajectory(std::vector<std::vector<float>> trajectory_input,float delay, float xlim,float ylim)
{
    // trajectory_input is a 2d matrix in format of {t=0{x1,y1,z1,x2,y2....},
    //                                               t=1{x1,y1,z1,x2,y2....}}

    std::vector<std::vector<float>> xcol;
    std::vector<std::vector<float>> ycol;
    std::vector<std::vector<float>> zcol;

    for (int i =0; i < trajectory_input.size(); ++i)
    {
        std::vector<float> xcol_vec;
        std::vector<float> ycol_vec;
        std::vector<float> zcol_vec;
        for (int j = 0; j < trajectory_input[0].size(); j+=3)
        {

            float xvalue = trajectory_input[i][j];
            float yvalue = trajectory_input[i][j+1];
            float zvalue = trajectory_input[i][j+2];

            xcol_vec.push_back(xvalue);
            ycol_vec.push_back(yvalue);
            zcol_vec.push_back(zvalue);
        }
        xcol.push_back(xcol_vec);
        ycol.push_back(ycol_vec);
        zcol.push_back(zcol_vec);
    }

    //std::cout << "Printing 2d vectors: xcol, ycol,zcol"<< std::endl;
    //Print2DVec(xcol);
    //std::cout << std::endl;
    //Print2DVec(ycol);
    //std::cout << std::endl;
    //Print2DVec(zcol);
    //std::cout << std::endl;


    namespace plt= matplotlibcpp;
    for (int frame =0; frame < trajectory_input.size();++frame)
    {

        //break;
        plt::clf();
        //std::string label = "Simulation Time: " + std::to_string(frame) + " Simulation Temp: " + std::to_string(temperature_list[frame]) + "F";
        std::string label = "Simulation Time: " + std::to_string(frame) + " Simulation Temp: 300K ";
        plt::named_plot(label,xcol[frame],ycol[frame],"bo");
        plt::axhline(ylim-.02,0,1,{{"color", "red"}, {"linestyle", "--"}});
        plt::axhline(0+.02,0,1,{{"color", "red"}, {"linestyle", "--"}});
        plt::axvline(ylim-.02,0,1,{{"color", "red"}, {"linestyle", "--"}});
        plt::axvline(0+.02,0,1,{{"color", "red"}, {"linestyle", "--"}});
        //plt::plot(xcol[0],ycol[0],"ro");
        //plt::plot(flower_xcol,flower_ycol,"go");
        plt::xlim(xlim-xlim,ylim);
        plt::ylim(xlim-ylim,ylim);
        plt::legend();
        plt::draw();
        plt::pause(delay);
    }
}

void Plot2D(std::vector<std::vector<float>> trajectory_input,float delay, float xlim,float ylim)
{
    std::vector<float> xcol;
    std::vector<float> ycol;

    for (int i =0; i < trajectory_input[0].size(); i+=3)
    {

        float x = trajectory_input[0][i];
        float y = trajectory_input[0][i+1];
        std::cout << "x: " << x << " y: " << y << std::endl;

        xcol.push_back(x);
        ycol.push_back(y);
    }

    std::cout << "xcol.size(): " << xcol.size() << std::endl;
    std::cout << "ycol.size(): " << ycol.size() << std::endl;

    namespace plt = matplotlibcpp;


    plt::plot(xcol,ycol,"ro");
    //plt::plot(xcol[0],ycol[0],"ro");
    //plt::plot(flower_xcol,flower_ycol,"go");
    plt::xlim(-xlim,ylim);
    plt::ylim(-ylim,ylim);
    //plt::legend();
    //plt::draw();
    plt::pause(delay);


}


// Apply PBC here did not work great because it used absolute position instead of relative position which could cause problems
/*
std::vector<float> ApplyPeriodicBoundaryConditions(std::vector<float> old_position_input,float box_length)
{
    std::cout << "Beginning of ApplyPeriodicBoundaryConditions: " << std::endl;

    std::vector<float> new_pbc_atom_position;

    for (int i = 0; i < old_position_input.size(); ++i)
    {
        std::cout << "old_position_input[" << i << "] = " << old_position_input[i] << std::endl;
        float floor = std::floor(old_position_input[i]/box_length);
        std::cout << "floor value: " << floor << std::endl;
        float lfloor = box_length * floor;
        std::cout << "lfloor value: " << lfloor << std::endl;
        float position = old_position_input[i] - lfloor;
        std::cout << "position after boxlength shit : " << position << std::endl;
        new_pbc_atom_position.push_back(position);
    }

    std::cout << " End of ApplyPeriodicBoundaryConditions: " << std::endl;
    return new_pbc_atom_position;
}
*/


std::vector<std::vector<float>> CreateAtomCluster(float spacing, float gridsize)
{
    std::vector<std::vector<float>> coordinates;

    for (int i = 0; i < gridsize; ++i)
    {
        for (int j = 0; j< gridsize; ++j)
        {
            for (int k =0; k < gridsize; ++k)
            {
                float x_coord = i * spacing;
                float y_coord = j * spacing;
                float z_coord = k * spacing;

                coordinates.push_back({x_coord, y_coord, z_coord});
            }
        }
    }

    Print2DVec(coordinates);

    return coordinates;
}

std::vector<float> MIC_2DTrajectory(std::vector<float>& position_inp, float box_size_inp)
{
    std::vector<float> replicated_position_inp;
    int N_atoms = position_inp.size();

    for (int nx = -1; nx <= 1; ++nx)  // can add a nz loop if interested in 3d version but (O) increases greatly
    {
        for (int ny = -1; ny <= 1; ++ny)
        {
            for (int i = 0; i < N_atoms; ++i)
            {
                float x = position_inp[3*i] + nx*box_size_inp;
                float y = position_inp[(3*i) + 1] + ny*box_size_inp;
                float z = position_inp[(3*i) + 2];    // unchanged since we dont need z

                replicated_position_inp.push_back(x);
                replicated_position_inp.push_back(y);
                replicated_position_inp.push_back(z);
            }
        }
    }
    return replicated_position_inp;
}


// function to output the trajectory to a .csv or .txt file so that i don't have to print to consol
//      should reduce clutter on screen

void trajectory_output(std::vector<std::vector<float>> trajectory_input,std::string filename)
{

    std::ofstream output(filename);

    for (int i = 0; i < trajectory_input.size(); i = i +1)
    {
        for (int j= 0; j < trajectory_input[i].size(); j = j+1)
        {
            output << trajectory_input[i][j];

            if (j < trajectory_input[i].size() - 1)
            {
                output << ",";
            }
        }
        output << "\n";
    }
    output.close();
}


//////////////////////////////////////////////////////////////////////////////////////////////////////

std::vector<VDWInfo> ReadVDWFile(std::string filename)
{
    std::cout << "============================" << '\n';
    std::cout << " Beginning of ReadVDWFile: " << '\n';
    std::cout << "============================" << '\n';

    std::vector<VDWInfo> vdw_matrix;

    std::ifstream file(filename);
    std::string line;

    std::cout << " Attempting to open filename: " << filename << '\n';

    if (!file.is_open())
    {
        throw std::runtime_error("Could not open VDW_radius.txt in ReadVDWFile method");
    }

    // reads the first line in file and stores it in variable line. discards header when we get to while loop
    std::getline(file,line); // skips the url comment
    std::getline(file,line); // skipps column header

    std::cout << "crap" << '\n';

    while (std::getline(file,line))
    {
        //std::cout << "line output: " << line << '\n';
        std::stringstream ss(line); // turns the line string into individual characters that i can "iterate' through

        std::string atomic_number;
        std::string symbol;
        std::string name;
        std::string radius;

        std::getline(ss,atomic_number,','); // getline remebers its cursors place and only goes to the , before continuing to next
        std::getline(ss,symbol,',');
        std::getline(ss,name,',');
        std::getline(ss,radius,',');

        VDWInfo atom;

        atom.atomic_number = std::stoi(atomic_number);
        atom.atomic_symbol = symbol;
        atom.atom_name = name;

        if (radius.empty())
        {
            atom.vdw_radius = -1.0f;
        }
        else{atom.vdw_radius = std::stof(radius);}

        vdw_matrix.push_back(atom);
    }

    std::cout << "vdw_matrix: " << '\n';
    Print2DVec(vdw_matrix);


    std::cout << "============================" << '\n';
    std::cout << " End of ReadVDWFile: " << '\n';
    std::cout << "============================" << '\n';
    return vdw_matrix;
}



std::string ToLower(std::string input)
{
    std::transform(input.begin(),input.end(),input.begin(),
        [](unsigned char c)
        {
            return std::tolower(c);
        });
    return input;
}


std::string RemoveWhitespace(std::string input)
{
    input.erase(
        std::remove_if(input.begin(),input.end(),
            [](unsigned char c)
            {
                return std::isspace(c);
            }),
            input.end()
            );
    return input;
}









