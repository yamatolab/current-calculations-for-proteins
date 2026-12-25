#include <iostream>
#include <string>
#include <vector>
#include <tuple>
#include <cmath>
#include <algorithm>
#include <queue>
#include <chrono>
#include <stdexcept>
#include <Eigen/Dense>
#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>
#include <pybind11/stl.h>
namespace py = pybind11;
using namespace Eigen;
using MatrixX3dRowMajor = Matrix<double, Dynamic, 3, RowMajor>;

class cal_treecode{
        
// public variables used for calculation
public:

    int   natom;                    // number of atoms
    int   n_crit;                   // n_crit (max number of atoms included in the smallest cell)
    float theta;                    // theta  (parameter to decide whether to use multipole expansion or not)
    float cutoff;                   // cutoff length for near_field interaction

    std::vector<double> charges;    // charges of atoms
    MatrixX3dRowMajor t_crd;        // coordinates of atoms
    MatrixX3dRowMajor t_vel;        // velocities of atoms

    std::vector<std::pair<int, int>> bonded_pairs;                              // list of bonded pairs
    std::vector<std::pair<std::string, std::vector<int>>> gname_iatoms_pairs;   // list of group name and number of atoms in the group
    std::vector<std::pair<std::string, std::vector<std::string>>> gpair_table;  // table of target group pairs
    std::vector<int> iatom_to_igroup;                                                   // mapping from atom index to group index

    // vars for vdw
    std::vector<int> atom_types;
    std::vector<double> c6s;
    std::vector<double> c12s; 
    // vectors for heat flux
    std::vector<std::vector<Vector3d>> hflux_ij;

    // Matrices for energy flux
    MatrixXd eflux_ij;

    // constructor
    cal_treecode():
        natom(0),
        n_crit(0),
        theta(0.0),
        cutoff(0.0),
        charges(std::vector<double>()),
        bonded_pairs(std::vector<std::pair<int, int>>()),
        gname_iatoms_pairs(std::vector<std::pair<std::string, std::vector<int>>>()),
        gpair_table(std::vector<std::pair<std::string, std::vector<std::string>>>()),
        iatom_to_igroup(std::vector<int>()),
        atom_types(std::vector<int>()),
        c6s(std::vector<double>()),
        c12s(std::vector<double>()),
        hflux_ij(std::vector<std::vector<Vector3d>>()),
        eflux_ij(MatrixXd::Zero(0, 0))
    {};


private:

    // number of group
    int ngrp = 0;

    // number of atom types
    int num_types = 0;

    // flags for flux type
    bool flag_heat   = false;
    bool flag_energy = false;

    // coefficient for electrostatic force
    static constexpr double COULOMB_CONST = 332.05221729;

    // vectors for heat flux
    std::vector<std::vector<Vector3d>> hflux_ij_near = std::vector<std::vector<Vector3d>>();
    std::vector<std::vector<Vector3d>> hflux_ij_far  = std::vector<std::vector<Vector3d>>();

    // Matrices for energy flux
    MatrixXd eflux_ij_near = MatrixXd::Zero(0, 0);
    MatrixXd eflux_ij_far  = MatrixXd::Zero(0, 0);

    // near and far pairs for each source atom
    std::vector<std::pair<int, std::vector<int>>> pairs_near;   // [[1, [atom1, atom2, ...]], [2, [atom1, atom2, ...]], ...]
    std::vector<std::pair<int, std::vector<int>>> pairs_far;    // [[1, [cell1, cell2, ...]], [2, [cell1, cell2, ...]], ...]

    // for debugging
    std::uint64_t count_near = 0;     // counter of atom-atom pairs
    std::uint64_t count_far  = 0;     // counter of atom-cell pairs

    bool output_to_err_file = false; // if true, output process time for each function to error file

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

public:
    // Structure of a cell
    struct Cell {
        int               nleaf;        // number of atoms(leaf) in the cell
        std::vector<int>  leaf;         // index of atoms in the cell
        int               nchild;       // number of child cells
        std::vector<int>  child;        // index of 8 child cells
        int               parent;       // index of parent cell
        Vector3d          rc;           // center of the cell
        double            r;            // radius of the cell
        Matrix<double, 10, 1> multipole;    // 10 multipoles
        Matrix<double, 3, 10> multipole_j;  // 3x10 multipoles_j

        Cell():
            nleaf(0),
            leaf(std::vector<int>(0)),
            nchild(0),
            child(std::vector<int>(8, 0)),
            parent(0),
            rc(Vector3d::Zero()),
            r(0.0),
            multipole(Matrix<double, 10, 1>::Zero()),
            multipole_j(Matrix<double, 3, 10>::Zero())
        {}
    };

    // Structure of all cells for each group
    struct All_cell {
        std::string group;
        std::vector<Cell> cells;

        All_cell():
            group(""),
            cells()
        {}
    };
    std::vector<All_cell> all_cells;

private:
    // Structure for calculating the radius and center of the root cell
    struct Root_r{
        Vector3d rc;
        double r;

        Root_r():
            rc(Vector3d::Zero()),
            r(0.0)
        {}
    };

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    void set_iatom_to_igroup(const VectorXi& input_iatom_to_igroup) {

        iatom_to_igroup.resize(natom);
        for (int i = 0; i < natom; i++){
            iatom_to_igroup[i] = input_iatom_to_igroup(i);
        }
        ngrp = input_iatom_to_igroup.maxCoeff();
    };

    void set_atom_type(const std::vector<int>& input_atom_types) {
        atom_types = input_atom_types;
        for (int i = 0; i < natom; i++){
            atom_types[i] = input_atom_types[i] - 1;
        }
    };

    void set_vdw_coeffs(const MatrixXd& input_c6s, const MatrixXd& input_c12s) {

        num_types = static_cast<int>(input_c6s.rows());
        c6s.resize(num_types * num_types);
        c12s.resize(num_types * num_types);
        for (int i = 0; i < num_types; i++){
            for (int j = 0; j < num_types; j++){

                int idx = i * num_types + j;
                c6s[idx] = input_c6s(i, j);
                c12s[idx] = input_c12s(i, j);
            }
        }
    };

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
public:
    // setup parameters
    void setup(const int& input_natom, const int& input_n_crit, const float& input_theta, const float& input_cutoff,
        const std::vector<double>& input_charges, \
        const std::vector<std::pair<int, int>>& input_bonded_pairs, \
        const std::vector<std::pair<std::string, std::vector<int>>>& input_gname_iatoms_pairs, \
        const std::vector<std::pair<std::string, std::vector<std::string>>>& input_gpair_table, \
        const VectorXi& input_iatom_to_igroup,
        const std::vector<int>& input_atom_types,
        const MatrixXd& input_c6s,
        const MatrixXd& input_c12s){

        std::uint64_t t0 = time_now();

        // set parameters
        natom   = input_natom;
        n_crit  = input_n_crit;
        theta   = input_theta;
        cutoff  = input_cutoff;
        charges = input_charges;

        bonded_pairs       = input_bonded_pairs;
        gname_iatoms_pairs = input_gname_iatoms_pairs;
        gpair_table        = input_gpair_table;

        // convert input tables to std::vector format
        set_iatom_to_igroup(input_iatom_to_igroup);        
        set_atom_type(input_atom_types);
        set_vdw_coeffs(input_c6s, input_c12s);

        std::uint64_t t1 = time_now();
        if (output_to_err_file == true){
            std::cerr << "setup time: " << t1 - t0 << " seconds" << std::endl;
        }
    };

    // set flux type
    void set_flux(const std::string& flux_type){

        if (flux_type == "heat"){
            flag_heat = true;

            // initialize heat flux variables
            hflux_ij.resize(ngrp, std::vector<Vector3d>(ngrp, Vector3d::Zero()));
            hflux_ij_near.resize(ngrp, std::vector<Vector3d>(ngrp, Vector3d::Zero()));
            hflux_ij_far.resize(ngrp, std::vector<Vector3d>(ngrp, Vector3d::Zero()));

        }
        else if (flux_type == "energy"){
            flag_energy = true;

            // initialize energy flux variables
            eflux_ij      = MatrixXd::Zero(ngrp, ngrp);
            eflux_ij_near = MatrixXd::Zero(ngrp, ngrp);
            eflux_ij_far  = MatrixXd::Zero(ngrp, ngrp);

        }
        else{
            std::cerr << "Invalid flux type" << std::endl;
            std::exit(1);
        }
    };

    // read trajectory, initialize variables for flux calculation
    void initialize(const MatrixXd& crd, const MatrixXd& vel){
        std::uint64_t t0 = time_now();

        // initialize variables
        t_crd = crd;
        t_vel = vel;

        count_near = 0;
        count_far  = 0;

        // initialize flux variables
        if (flag_heat == true){
            hflux_ij.clear();
            hflux_ij_near.clear();
            hflux_ij_far.clear();
            hflux_ij.resize(ngrp, std::vector<Vector3d>(ngrp, Vector3d::Zero()));
            hflux_ij_near.resize(ngrp, std::vector<Vector3d>(ngrp, Vector3d::Zero()));
            hflux_ij_far.resize(ngrp, std::vector<Vector3d>(ngrp, Vector3d::Zero()));
        }
        else if (flag_energy == true){
            eflux_ij      = MatrixXd::Zero(ngrp, ngrp);
            eflux_ij_near = MatrixXd::Zero(ngrp, ngrp);
            eflux_ij_far  = MatrixXd::Zero(ngrp, ngrp);
        }

        std::uint64_t t1 = time_now();
        if (output_to_err_file == true){
            std::cerr << "initialize time: " << t1 - t0 << " seconds" << std::endl;
        }
    };

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

private:
    // calculate the center and radius of the cell 
    Root_r calculate_rc(std::vector<int>& atoms){

        Vector3d rc = Vector3d::Zero();
        Vector3d r = Vector3d::Zero();
        int size_atoms = atoms.size();
        
        MatrixXd crd_atom = MatrixXd::Zero(size_atoms,3);

        // add all atom coordinates to crd_atom
        for (int i = 0; i < size_atoms; i++){

            for (int j = 0; j < 3; j++){
                crd_atom(i,j) = t_crd(atoms[i]-1, j);
            }
        }

        // calculate center and radius of the cell
        for (int i = 0; i < 3; i++){

            double min_r = crd_atom.col(i).minCoeff();
            r(i) = abs(crd_atom.col(i).maxCoeff() - min_r) * 0.5;   // radius is half of abs(max - min)
            rc(i) = min_r + r(i);                                   // median of max and min
        }
        double max_r = r.maxCoeff();    // maximum radius among x, y, z

        // assign to structure Root_r
        Root_r root_r;
        root_r.rc = rc;
        root_r.r  = max_r;
        return root_r;
    };

    // put new child cell to cells
    void add_child(int octant, int idx_current, std::vector<Cell>& cells){

        // insert new child cell to the end of cells
        cells.push_back(Cell());

        int idx_child = cells.size() - 1;

        // calculate center and radius of the new child cell
        cells[idx_child].r     = cells[idx_current].r * 0.5;
        cells[idx_child].rc(0) = cells[idx_current].rc(0) + cells[idx_child].r * ((octant & 1) * 2 - 1);
        cells[idx_child].rc(1) = cells[idx_current].rc(1) + cells[idx_child].r * ((octant & 2) - 1);
        cells[idx_child].rc(2) = cells[idx_current].rc(2) + cells[idx_child].r * ((octant & 4) / 2 - 1);

        cells[idx_child].parent = idx_current;

        // link new child cell to its parent cell
        cells[idx_current].child[octant] = idx_child;
        cells[idx_current].nchild        = (cells[idx_current].nchild | (1 << octant));
    };

    // split cell which has more than n_crit atoms (replace atoms in a cell to its child cells)
    void split_cell(int idx_current, std::vector<Cell>& cells) {

        std::queue<int> cell_queue;
        cell_queue.push(idx_current);
    
        // split cells until all child cells have n_crit or less atoms
        while (!(cell_queue.empty())) {
            int idx_curr_cell = cell_queue.front();
            cell_queue.pop();
    
            // reassign atoms in the cell to its child cells
            for (int i = 0; i < cells[idx_curr_cell].nleaf; i++) {

                int atom_current     = cells[idx_curr_cell].leaf[i];
                int idx_atom_current = atom_current - 1;

                int octant = (t_crd(idx_atom_current, 0) > cells[idx_curr_cell].rc(0)) + \
                             ((t_crd(idx_atom_current, 1) > cells[idx_curr_cell].rc(1)) << 1) + \
                             ((t_crd(idx_atom_current, 2) > cells[idx_curr_cell].rc(2)) << 2);   // determine octant
    
                // if the child cell does not exist, create it
                if (!(cells[idx_curr_cell].nchild & (1 << octant))) {
                    add_child(octant, idx_curr_cell, cells);
                }
                
                // put atom to the child cell
                int idx_child = cells[idx_curr_cell].child[octant];
                cells[idx_child].leaf.push_back(atom_current);
                cells[idx_child].nleaf += 1;

                if (cells[idx_child].nleaf > n_crit) {
                    cell_queue.push(idx_child);
                }
            }
        }
    };

public:
    // create all_cells for all groups (main function to setup cells)
    std::vector<All_cell> setup_all_cells(){
        std::uint64_t t0 = time_now();

        all_cells = std::vector<All_cell>();
        int size_group = gname_iatoms_pairs.size();
        all_cells.reserve(size_group);

        for (int i = 0; i < size_group; i++){

            std::string group = gname_iatoms_pairs[i].first;
            std::vector<int> iatoms = gname_iatoms_pairs[i].second;
            int num_iatoms = iatoms.size();

            // set root cell
            All_cell all_cell;
            all_cell.group = group;
            all_cell.cells = std::vector<Cell>();

            std::vector<Cell>& cells = all_cell.cells;
            cells.push_back(Cell());
            Root_r root_r = calculate_rc(iatoms);
            cells[0].rc = root_r.rc;
            cells[0].r  = root_r.r;

            for (int j = 0; j < num_iatoms; j++){

                // start from the root cell
                int idx_current = 0;            // index of current cell
                int idx_atom = iatoms[j] - 1;

                while (cells[idx_current].nleaf > n_crit) {

                    // put atom to the current cell, then go to the child cell
                    cells[idx_current].leaf.push_back(iatoms[j]);
                    Vector3d crd_atom = t_crd.row(idx_atom);
                    cells[idx_current].nleaf += 1;

                    int octant = (crd_atom(0) > cells[idx_current].rc(0)) + \
                                 ((crd_atom(1) > cells[idx_current].rc(1)) << 1) + \
                                 ((crd_atom(2) > cells[idx_current].rc(2)) << 2);  // determine octant
             
                    // if the child cell does not exist, create it
                    if (!(cells[idx_current].nchild & (1 << octant))){
                        add_child(octant, idx_current, cells);
                    }
                    // go to the child cell
                    idx_current = cells[idx_current].child[octant];
                }
                // put atom to the current cell
                cells[idx_current].leaf.push_back(iatoms[j]);
                cells[idx_current].nleaf += 1;

                // if the current cell has more than n_crit atoms, split it
                if (cells[idx_current].nleaf > n_crit){
                    split_cell(idx_current, cells);
                }
            }
            all_cells.push_back(all_cell);
        }
        std::uint64_t t1 = time_now();
        if (output_to_err_file == true){
            std::cerr << "setup_all_cells time: " << t1 - t0 << " seconds" << std::endl;
        }
        return all_cells;
    };

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

public:
    // get all_cells
    void get_all_cells(const std::vector<All_cell>& all_cells_input){

        all_cells = all_cells_input;  
    };    

private:
    // calculate multipole/multipole_j of a cell
    void cal_multipole(
        Matrix<double, 10, 1>& multipole, Matrix<double, 3, 10>& multipole_j,
        Vector3d& rc, std::vector<int>& atoms){
        
        int size_atoms = atoms.size();
        
        for (int i = 0; i < size_atoms; i++){

            int idx_atom = atoms[i] - 1;

            Vector3d crd_atom = t_crd.row(idx_atom);
            double dx = rc(0) - crd_atom(0);
            double dy = rc(1) - crd_atom(1);
            double dz = rc(2) - crd_atom(2);
            double qj = charges[idx_atom];

            double qjdx = qj * dx;
            double qjdy = qj * dy;
            double qjdz = qj * dz;
            
            Matrix<double, 10, 1> multipole_atom;

            // calculate multipole
            multipole_atom(0) = qj * 1.0;
            multipole_atom(1) = qjdx;
            multipole_atom(2) = qjdy;
            multipole_atom(3) = qjdz;
            multipole_atom(4) = qjdx * dx * 0.5;
            multipole_atom(5) = qjdy * dy * 0.5;
            multipole_atom(6) = qjdz * dz * 0.5;
            multipole_atom(7) = qjdx * dy;
            multipole_atom(8) = qjdy * dz;
            multipole_atom(9) = qjdz * dx;
            
            multipole += multipole_atom;

            // calculate multipole_j
            for (int j = 0; j < 3; j++){
                multipole_j.row(j) += multipole_atom.transpose() * crd_atom(j);
            }
        }
    };

    // calculate multipoles for all cells (only which do not have child cells)
    void cal_p(){
        int size_all_cells = all_cells.size();

        for (int i = 0; i < size_all_cells; i++){

            std::vector<Cell>& cells = all_cells[i].cells;
            int size_cells = cells.size();

            for (int j = 0; j < size_cells; j++){
               
                Cell& cell = cells[j];

                // skip if the cell has child cells
                if (cell.nchild != 0){
                    continue;
                }
                else {
                    cal_multipole(cell.multipole, cell.multipole_j, cell.rc, cell.leaf);
                }
            }
        }
    };

    // calculate multipoles of parent cells from child cells
    void cal_M2M(){

        int size_all_cells = all_cells.size();

        for (int i = 0; i < size_all_cells; i++){

            std::vector<Cell>& cells = all_cells[i].cells;
            int cells_size = cells.size();

            for (int i = 0; i < cells_size - 1; i++){

                int i_inv = cells_size - 1 - i;

                int idx_p = cells[i_inv].parent;    // index of parent cell
                int idx_c = i_inv;                  // index of child cell
            
                Matrix<double, 10, 1>& p_multipole = cells[idx_p].multipole;
                Matrix<double, 10, 1>& c_multipole = cells[idx_c].multipole;
                Vector3d& p_rc = cells[idx_p].rc;
                Vector3d& c_rc = cells[idx_c].rc;
                
                double dx = p_rc(0) - c_rc(0);
                double dy = p_rc(1) - c_rc(1);
                double dz = p_rc(2) - c_rc(2);
                double Mx = c_multipole(0) * dx;
                double My = c_multipole(0) * dy;
                double Mz = c_multipole(0) * dz;

                // calculate multipole of parent cell from child cell
                p_multipole(0) += c_multipole(0);
                p_multipole(1) += c_multipole(1) + Mx;
                p_multipole(2) += c_multipole(2) + My;
                p_multipole(3) += c_multipole(3) + Mz;
                p_multipole(4) += c_multipole(4) + dx * c_multipole(1) + 0.5 * Mx * dx;
                p_multipole(5) += c_multipole(5) + dy * c_multipole(2) + 0.5 * My * dy;
                p_multipole(6) += c_multipole(6) + dz * c_multipole(3) + 0.5 * Mz * dz;
                p_multipole(7) += c_multipole(7) + dy * c_multipole(1) + dx * c_multipole(2) + Mx * dy;
                p_multipole(8) += c_multipole(8) + dz * c_multipole(2) + dy * c_multipole(3) + My * dz;
                p_multipole(9) += c_multipole(9) + dx * c_multipole(3) + dz * c_multipole(1) + Mz * dx;

                Matrix<double, 3, 10>& p_multipole_j = cells[idx_p].multipole_j;
                Matrix<double, 3, 10>& c_multipole_j = cells[idx_c].multipole_j;

                // calculate multipole_j of parent cell from child cell
                for (int j = 0; j < 3; j++){

                    double Mjx = c_multipole_j(j, 0) * dx;
                    double Mjy = c_multipole_j(j, 0) * dy;
                    double Mjz = c_multipole_j(j, 0) * dz;

                    p_multipole_j(j, 0) += c_multipole_j(j, 0);
                    p_multipole_j(j, 1) += c_multipole_j(j, 1) + Mjx;
                    p_multipole_j(j, 2) += c_multipole_j(j, 2) + Mjy;
                    p_multipole_j(j, 3) += c_multipole_j(j, 3) + Mjz;
                    p_multipole_j(j, 4) += c_multipole_j(j, 4) + dx * c_multipole_j(j, 1) + 0.5 * Mjx * dx;
                    p_multipole_j(j, 5) += c_multipole_j(j, 5) + dy * c_multipole_j(j, 2) + 0.5 * Mjy * dy;
                    p_multipole_j(j, 6) += c_multipole_j(j, 6) + dz * c_multipole_j(j, 3) + 0.5 * Mjz * dz;
                    p_multipole_j(j, 7) += c_multipole_j(j, 7) + dy * c_multipole_j(j, 1) + dx * c_multipole_j(j, 2) + Mjx * dy;
                    p_multipole_j(j, 8) += c_multipole_j(j, 8) + dz * c_multipole_j(j, 2) + dy * c_multipole_j(j, 3) + Mjy * dz;
                    p_multipole_j(j, 9) += c_multipole_j(j, 9) + dx * c_multipole_j(j, 3) + dz * c_multipole_j(j, 1) + Mjz * dx;
                }
            }
        }
    };

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // determine near and far cells for each source atom
    void determine_near_far(int num_source, int idx_p, int idx_pair, const std::vector<Cell>& cells){

        int      idx_source = num_source - 1;
        Vector3d crd_source = t_crd.row(idx_source);

        std::queue<int> cell_queue;
        cell_queue.push(idx_p);

        while (!cell_queue.empty()){
            int idx_p = cell_queue.front();                     // index of current parent cell
            cell_queue.pop();
        
            if (cells[idx_p].nleaf > n_crit){

                for (int octant = 0; octant < 8; octant++){
                    
                    if (cells[idx_p].nchild & (1 << octant)) {
                        
                        int       idx_c = cells[idx_p].child[octant]; // index of current child cell
                        const Vector3d& rc    = cells[idx_c].rc;
                        
                        double dx = crd_source(0) - rc(0);
                        double dy = crd_source(1) - rc(1);
                        double dz = crd_source(2) - rc(2);
                        double r  = sqrt(dx * dx + dy * dy + dz * dz);

                        double min_len = r - 1.7320508 * cells[idx_c].r;        // the minimum length of particle(source) - particle(target in cell[c]) 

                        if (min_len < cutoff || cells[idx_c].r > 2.0 * theta * r){

                            cell_queue.push(idx_c);
                        }
                        else{
                            pairs_far[idx_pair].second.push_back(idx_c);
                        }      
                    }
                }
            }
            else {
                pairs_near[idx_pair].second.push_back(idx_p);
            }
        }
    };

    // calculate force and flux for near atom-atom pairs
    void cal_force_hflux_near(const std::vector<Cell>& cells){
        std::uint64_t t0 = time_now();

        int size_source = pairs_near.size();
        for (int i = 0; i < size_source; i++){

            int num_source = pairs_near[i].first;
            std::vector<int>& pairs = pairs_near[i].second;

            int size_pairs = pairs.size();
            if (size_pairs == 0){
                continue;
            }
            
            int      idx_source = num_source - 1;
            Vector3d crd_source = t_crd.row(idx_source);
            Vector3d vi         = t_vel.row(idx_source);
            double   charge_i   = charges[idx_source] * COULOMB_CONST;
            int igrp = iatom_to_igroup[idx_source];
            
            int type_source = atom_types[idx_source];

            Vector3d h_temp = Vector3d::Zero();

            for (int j = 0; j < size_pairs; j++){

                int idx_cell = pairs[j];
                const std::vector<int>& atom_pairs = cells[idx_cell].leaf;
                int num_target = atom_pairs.size();

                count_near += num_target;
                
                for (int k = 0; k < num_target; k++){

                    int idx_target = atom_pairs[k] - 1;

                    if (idx_target == idx_source){
                        continue;
                    }

                    Vector3d crd_target = t_crd.row(idx_target);
                    Vector3d rij = crd_source - crd_target;
                    double rx = rij(0);
                    double ry = rij(1);
                    double rz = rij(2);
                
                    double r = sqrt(rx * rx + ry * ry + rz * rz);

                    double inv_r   = 1.0 / r;
                    double inv_r2  = inv_r * inv_r;
                    double inv_r3  = inv_r * inv_r2;            // 1/r^3
                    double inv_r6  = inv_r3 * inv_r3;           // 1/r^6
                    double inv_r8  = inv_r2 * inv_r6;           // 1/r^8
                    double inv_r14 = inv_r6 * inv_r8;           // 1/r^14

                    double charge_j = charges[idx_target];
                    double coulomb  = charge_i * charge_j * inv_r3;

                    int type_target = atom_types[idx_target];

                    int type_pair = type_source * num_types + type_target;
                    double c6  = c6s[type_pair];
                    double c12 = c12s[type_pair];
                    double vdw = 12.0 * c12 * inv_r14 - 6.0 * c6 * inv_r8;
                
                    Vector3d fij = rij * (coulomb + vdw); // electrostatic + vdw force

                    h_temp += rij * (fij.dot(vi)); // heat flux contribution
                }
            }
            Vector3d h_ij = h_temp * 0.5;

            int idx_target = cells[0].leaf[0] - 1;
            int jgrp = iatom_to_igroup[idx_target];

            hflux_ij_near[igrp-1][jgrp-1] += h_ij;
            if (igrp != jgrp){
                hflux_ij_near[jgrp-1][igrp-1] += h_ij;
            }
        }
        std::uint64_t t1 = time_now();
        if (output_to_err_file == true){
            std::cerr << "cal_force_near time: " << t1 - t0 << std::endl;
        }
    };

    // calculate force and flux for near atom-atom pairs
    void cal_force_eflux_near(const std::vector<Cell>& cells){
        std::uint64_t t0 = time_now();

        int size_source = pairs_near.size();
        for (int i = 0; i < size_source; i++){

            int num_source = pairs_near[i].first;
            std::vector<int>& pairs = pairs_near[i].second;

            int size_pairs = pairs.size();
            if (size_pairs == 0){
                continue;
            }

            int      idx_source = num_source - 1;
            Vector3d crd_source = t_crd.row(idx_source);
            Vector3d vi         = t_vel.row(idx_source);
            double   charge_i   = charges[idx_source] * COULOMB_CONST;
            
            int type_source = atom_types[idx_source];
            Vector3d fij = Vector3d::Zero();
            int igrp = iatom_to_igroup[idx_source];


            for (int j = 0; j < size_pairs; j++){

                int idx_cell = pairs[j];
                const std::vector<int>& atom_pairs = cells[idx_cell].leaf;
                int num_target = atom_pairs.size();


                count_near += num_target;
                
                for (int k = 0; k < num_target; k++){

                    int idx_target = atom_pairs[k] - 1;

                    if (idx_target == idx_source){
                        continue;
                    }

                    Vector3d crd_target = t_crd.row(idx_target);
                    Vector3d rij = crd_source - crd_target;
                    double rx = rij(0);
                    double ry = rij(1);
                    double rz = rij(2);
                
                    double r = sqrt(rx * rx + ry * ry + rz * rz);

                    double inv_r   = 1.0 / r;
                    double inv_r2  = inv_r * inv_r;
                    double inv_r3  = inv_r * inv_r2;            // 1/r^3
                    double inv_r6  = inv_r3 * inv_r3;           // 1/r^6
                    double inv_r8  = inv_r2 * inv_r6;           // 1/r^8
                    double inv_r14 = inv_r6 * inv_r8;           // 1/r^14

                    double charge_j = charges[idx_target];
                    double coulomb  = charge_i * charge_j * inv_r3;

                    int type_target = atom_types[idx_target];

                    int type_pair = type_source * num_types + type_target;
                    double c6  = c6s[type_pair];
                    double c12 = c12s[type_pair];
                    double vdw = 12.0 * c12 * inv_r14 - 6.0 * c6 * inv_r8;
                
                    // double e_ij = rij.dot(vi) * (coulomb + vdw)* 0.5;

                    Vector3d f = rij * (coulomb + vdw); // electrostatic + vdw force
                    int jgrp = iatom_to_igroup[idx_target]; 
                    if (igrp != jgrp){
                        fij += f;                    
                    }
                    else if (idx_source < idx_target) {
                        fij += f;
                    }
                    else {
                        fij -= f;
                    }
                }
            }
            double e_ij = fij.dot(vi) * 0.5;

            int idx_target = cells[0].leaf[0] - 1;
            int jgrp = iatom_to_igroup[idx_target];
            
            eflux_ij_near(igrp-1, jgrp-1) += e_ij;
            if (igrp != jgrp){
                eflux_ij_near(jgrp-1, igrp-1) -= e_ij;
            }
        }
        std::uint64_t t1 = time_now();
        if (output_to_err_file == true){
            std::cerr << "cal_force_near time: " << t1 - t0 << std::endl;
        }
    };

    // calculate force and flux for far atom-cell pairs
    void cal_force_hflux_far(const std::vector<Cell>& cells){

        std::uint64_t t0 = time_now();

        int size_source = pairs_far.size();
        Matrix<double, 10, 1> bJx, bJy, bJz;
        Matrix<double, 10, 3> bJ;

        for (int i = 0; i < size_source; i++){

            int num_source = pairs_far[i].first;
            std::vector<int>& pairs = pairs_far[i].second;

            int size_pairs = pairs.size();
            if (size_pairs == 0){
                continue;
            }

            int idx_source = num_source - 1;
            
            Vector3d vi = t_vel.row(idx_source);
            double charge = charges[idx_source] * COULOMB_CONST;

            int igrp    = iatom_to_igroup[idx_source];
            Vector3d crd_source = t_crd.row(idx_source);

            Vector3d f_temp = Vector3d::Zero();
            Vector3d bJ_mat_vi = Vector3d::Zero();

            for (int j = 0; j < size_pairs; j++){

                int   idx_cell = pairs[j];
                const Cell& cell     = cells[idx_cell];

                const Vector3d& rc = cell.rc;
                double   dx = crd_source(0) - rc(0);
                double   dy = crd_source(1) - rc(1);
                double   dz = crd_source(2) - rc(2);
                double   r  = sqrt(dx * dx + dy * dy + dz * dz);

                double inv_r = 1.0 / r;                     // 1/r
                double r2 = inv_r * inv_r;                  // 1/r^2
                double r3 = inv_r * r2;                     // 1/r^3
                double r5 = 3.0 * r2 * r3;                  // 3/r^5
                double r7 = 5.0 * r2 * r5;                  // 15/r^7

                double dx2 = dx * dx;                       // dx^2
                double dy2 = dy * dy;                       // dy^2
                double dz2 = dz * dz;                       // dz^2

                double dxdy = dx * dy;                      // dxdy
                double dydz = dy * dz;                      // dydz
                double dzdx = dz * dx;                      // dzdx

                double dxr5 = dx * r5;                  // 3dx/r^5
                double dyr5 = dy * r5;                  // 3dy/r^5
                double dzr5 = dz * r5;                  // 3dz/r^5

                double dxdydz = dxdy * dz * r7;        // 15dxdydz/r^7
                double dx2dy  = dx2 * dy * r7;         // 15dx^2dy/r^7
                double dy2dz  = dy2 * dz * r7;         // 15dy^2dz/r^7
                double dz2dx  = dz2 * dx * r7;         // 15dz^2dx/r^7
                double dy2dx  = dy2 * dx * r7;         // 15dy^2dx/r^7
                double dz2dy  = dz2 * dy * r7;         // 15dz^2dy/r^7
                double dx2dz  = dx2 * dz * r7;         // 15dx^2dz/r^7

                // calculate bJx
                bJx(0) = -dx * r3;                          // -dx/r^3
                bJx(1) = -r3 + dx2 * r5;                    // -1/r^3  + 3dx^2/r^5
                bJx(2) = dxdy * r5;                         // 0       + 3dydx/r^5
                bJx(3) = dzdx * r5;                         // 0       + 3dzdx/r^5
                bJx(4) = 3 * dxr5 - dx2 * dx * r7;          // 9dx/r^5 - 15dx^3/r^7
                bJx(5) =     dxr5 - dy2dx;                  // 3dx/r^5 - 15dy^2dx/r^7
                bJx(6) =     dxr5 - dz2dx;                  // 3dx/r^5 - 15dz^2dx/r^7
                bJx(7) =     dyr5 - dx2dy;                  // 3dy/r^5 - 15dx^2dy/r^7
                bJx(8) =          - dxdydz;                 // 0       - 15dydzdx/r^7
                bJx(9) =     dzr5 - dx2dz;                  // 3dz/r^5 - 15dx^2dz/r^7

                // calculate bJy
                bJy(0) = -dy * r3;                          // -dy/r^3
                bJy(1) = bJx(2);                            // 0       + 3dxdy/r^5
                bJy(2) = -r3 + dy2 * r5;                    // -1/r^3  + 3dy^2/r^5
                bJy(3) = dydz * r5;                         // 0       + 3dzdy/r^5
                bJy(4) = bJx(7);                            // 3dy/r^5 - 15dx^2dy/r^7
                bJy(5) = 3 * dyr5 - dy2 * dy * r7;          // 9dy/r^5 - 15dy^3/r^7
                bJy(6) =     dyr5 - dz2dy;                  // 3dy/r^5 - 15dz^2dy/r^7
                bJy(7) = bJx(5);                            // 3dx/r^5 - 15dxdy^2/r^7
                bJy(8) =     dzr5 - dy2dz;                  // 3dz/r^5 - 15dydzdy/r^7
                bJy(9) = bJx(8);                            // 0       - 15dzdxdy/r^7

                // calculate bJz
                bJz(0) = -dz * r3;                          // -dz/r^3
                bJz(1) = bJx(3);                            // 0       + 3dxdz/r^5
                bJz(2) = bJy(3);                            // 0       + 3dydz/r^5
                bJz(3) = -r3 + dz2 * r5;                    // -1/r^3  + 3dz^2/r^5
                bJz(4) = bJx(9);                            // 3dz/r^5 - 15dx^2dz/r^7
                bJz(5) = bJy(8);                            // 3dz/r^5 - 15dy^2dz/r^7
                bJz(6) = 3 * dzr5 - dz2 * dz * r7;          // 9dz/r^5 - 15dz^3/r^7
                bJz(7) = bJx(8);                            // 0       - 15dxdydz/r^7
                bJz(8) = bJy(6);                            // 3dy/r^5 - 15dydz^2/r^7
                bJz(9) = bJx(6);                            // 3dx/r^5 - 15dzdxdz/r^7

                // calculate multipole
                const Matrix<double, 10, 1>& multipole = cell.multipole;

                double   fx = multipole.dot(bJx);
                double   fy = multipole.dot(bJy);
                double   fz = multipole.dot(bJz);
                Vector3d f  = Vector3d(-fx, -fy, -fz);

                const Matrix<double, 3, 10>& multipole_j = cell.multipole_j;
                bJ.col(0) = bJx;
                bJ.col(1) = bJy;
                bJ.col(2) = bJz;
                Matrix<double, 10, 1> bJ_vi = bJ * vi;

                f_temp += f;
                bJ_mat_vi -= multipole_j * bJ_vi;
            }
            Vector3d h_ij = ( crd_source * f_temp.dot(vi) - bJ_mat_vi ) * 0.5 * charge;

            int idx_target = cells[0].leaf[0] - 1;
            int Jgrp = iatom_to_igroup[idx_target];

            hflux_ij_far[igrp-1][Jgrp-1] += h_ij;
            if (igrp != Jgrp){
                hflux_ij_far[Jgrp-1][igrp-1] += h_ij;
            }
            count_far += size_pairs;

        }
        std::uint64_t t1 = time_now();
        if (output_to_err_file == true){
            std::cerr << "cal_force_far time: " << t1 - t0 << std::endl;
        }
    };

    // calculate force and flux for far atom-cell pairs
    void cal_force_eflux_far(const std::vector<Cell>& cells){

        std::uint64_t t0 = time_now();

        int size_source = pairs_far.size();
        Matrix<double, 10, 1> bJx, bJy, bJz;

        for (int i = 0; i < size_source; i++){

            int num_source = pairs_far[i].first;
            std::vector<int>& pairs = pairs_far[i].second;

            int size_pairs = pairs.size();
            if (size_pairs == 0){
                continue;
            }

            int idx_source = num_source - 1;
            
            Vector3d   vi = t_vel.row(idx_source);
            double charge = charges[idx_source] * COULOMB_CONST;
            int      igrp = iatom_to_igroup[idx_source];

            Vector3d crd_source = t_crd.row(idx_source);
            Vector3d        fiJ = Vector3d::Zero();

            for (int j = 0; j < size_pairs; j++){

                int   idx_cell = pairs[j];
                const Cell& cell     = cells[idx_cell];

                Vector3d rc = cell.rc;
                double   dx = crd_source(0) - rc(0);
                double   dy = crd_source(1) - rc(1);
                double   dz = crd_source(2) - rc(2);
                double   r  = sqrt(dx * dx + dy * dy + dz * dz);

                double inv_r = 1.0 / r;                     // 1/r
                double r2 = inv_r * inv_r;                  // 1/r^2
                double r3 = r2 * inv_r;                     // 1/r^3
                double r5 = r3 * r2 * 3;                    // 3/r^5
                double r7 = r5 * r2 * 5;                    // 15/r^7

                double dx2 = dx * dx;                       // dx^2
                double dy2 = dy * dy;                       // dy^2
                double dz2 = dz * dz;                       // dz^2

                double dxdy = dx * dy;                      // dxdy
                double dydz = dy * dz;                      // dydz
                double dzdx = dz * dx;                      // dzdx

                double dxr5 = dx * r5;                  // 3dx/r^5
                double dyr5 = dy * r5;                  // 3dy/r^5
                double dzr5 = dz * r5;                  // 3dx/r^5

                double dxdydz = dxdy * dz * r7;        // 15dxdydz/r^7
                double dx2dy  = dx2 * dy * r7;         // 15dx^2dy/r^7
                double dy2dz  = dy2 * dz * r7;         // 15dy^2dz/r^7
                double dz2dx  = dz2 * dx * r7;         // 15dz^2dx/r^7
                double dy2dx  = dy2 * dx * r7;         // 15dy^2dx/r^7
                double dz2dy  = dz2 * dy * r7;         // 15dz^2dy/r^7
                double dx2dz  = dx2 * dz * r7;         // 15dx^2dz/r^7

                // calculate bJx
                bJx(0) = -dx * r3;                          // -dx/r^3
                bJx(1) = -r3 + dx2 * r5;                    // -1/r^3  + 3dx^2/r^5
                bJx(2) = dxdy * r5;                         // 0       + 3dydx/r^5
                bJx(3) = dzdx * r5;                         // 0       + 3dzdx/r^5
                bJx(4) = 3 * dxr5 - dx2 * dx * r7;          // 9dx/r^5 - 15dx^3/r^7
                bJx(5) =     dxr5 - dy2dx;                  // 3dx/r^5 - 15dy^2dx/r^7
                bJx(6) =     dxr5 - dz2dx;                  // 3dx/r^5 - 15dz^2dx/r^7
                bJx(7) =     dyr5 - dx2dy;                  // 3dy/r^5 - 15dx^2dy/r^7
                bJx(8) =          - dxdydz;                 // 0       - 15dydzdx/r^7
                bJx(9) =     dzr5 - dx2dz;                  // 3dz/r^5 - 15dx^2dz/r^7

                // calculate bJy
                bJy(0) = -dy * r3;                          // -dy/r^3
                bJy(1) = bJx(2);                            // 0       + 3dxdy/r^5
                bJy(2) = -r3 + dy2 * r5;                    // -1/r^3  + 3dy^2/r^5
                bJy(3) = dydz * r5;                         // 0       + 3dzdy/r^5
                bJy(4) = bJx(7);                            // 3dy/r^5 - 15dx^2dy/r^7
                bJy(5) = 3 * dyr5 - dy2 * dy * r7;          // 9dy/r^5 - 15dy^3/r^7
                bJy(6) =     dyr5 - dz2dy;                  // 3dy/r^5 - 15dz^2dy/r^7
                bJy(7) = bJx(5);                            // 3dx/r^5 - 15dxdy^2/r^7
                bJy(8) =     dzr5 - dy2dz;                  // 3dz/r^5 - 15dydzdy/r^7
                bJy(9) = bJx(8);                            // 0       - 15dzdxdy/r^7

                // calculate bJz
                bJz(0) = -dz * r3;                          // -dz/r^3
                bJz(1) = bJx(3);                            // 0       + 3dxdz/r^5
                bJz(2) = bJy(3);                            // 0       + 3dydz/r^5
                bJz(3) = -r3 + dz2 * r5;                    // -1/r^3  + 3dz^2/r^5
                bJz(4) = bJx(9);                            // 3dz/r^5 - 15dx^2dz/r^7
                bJz(5) = bJy(8);                            // 3dz/r^5 - 15dy^2dz/r^7
                bJz(6) = 3 * dzr5 - dz2 * dz * r7;          // 9dz/r^5 - 15dz^3/r^7
                bJz(7) = bJx(8);                            // 0       - 15dxdydz/r^7
                bJz(8) = bJy(6);                            // 3dy/r^5 - 15dydz^2/r^7
                bJz(9) = bJx(6);                            // 3dx/r^5 - 15dzdxdz/r^7

                // calculate multipole
                const Matrix<double, 10, 1>& multipole = cell.multipole;

                double   fx = multipole.dot(bJx);
                double   fy = multipole.dot(bJy);
                double   fz = multipole.dot(bJz);
                Vector3d f  = Vector3d(-fx, -fy, -fz);
                fiJ += f;

            }
            int idx_target = cells[0].leaf[0] - 1;
            int Jgrp = iatom_to_igroup[idx_target];

            double e_ij = fiJ.dot(vi) * 0.5 * charge;

            eflux_ij_far(igrp-1, Jgrp-1) += e_ij;
            if (igrp != Jgrp){
                eflux_ij_far(Jgrp-1, igrp-1) -= e_ij;
            }
            count_far += size_pairs;

        }
        std::uint64_t t1 = time_now();
        if (output_to_err_file == true){
            std::cerr << "cal_force_far time: " << t1 - t0 << std::endl;
        }
    };

    // get atoms vector of a group
    const std::vector<int>& get_atoms(const std::string& source, const std::vector<std::pair<std::string, std::vector<int>>>& pairs) {

        for (const auto& pair : pairs) {

            if (pair.first == source) {
                return pair.second;
            }
        }
        throw std::runtime_error("Group name" + source + "not found in pairs.");
    };

    // get cells vector of a group
    const std::vector<Cell>& get_cells(const std::string& source, const std::vector<All_cell>& all_cells) {
        
        for (const auto& all_cell : all_cells) {

            if (all_cell.group == source) {
                return all_cell.cells;
            }
        }
        throw std::runtime_error("Group name" + source + "not found in all_cells.");
    };

    // calculate forces and fluxes for all required group pairs
    void cal_force_and_flux(){

        int size_table = gpair_table.size();
        for (int i = 0; i < size_table; i++){

            std::string source = gpair_table[i].first;
            std::vector<std::string> targets = gpair_table[i].second;
            int size_targets = targets.size();
        
            const std::vector<int>& source_atoms = get_atoms(source, gname_iatoms_pairs);
            int source_size = source_atoms.size();

            for (int j = 0; j < size_targets; j++){

                pairs_near.clear();
                pairs_far.clear();
                pairs_near.resize(source_size);
                pairs_far.resize(source_size);
                std::string target = targets[j];
                const std::vector<Cell>& cells = get_cells(target, all_cells);

                for (int k = 0; k < source_size; k++){

                    int num_source = source_atoms[k];
                    pairs_near[k].first = num_source;
                    pairs_far[k].first  = num_source;
                    determine_near_far(num_source, 0, k, cells);
                }
                if (flag_heat == true){
                    cal_force_hflux_near(cells);
                    cal_force_hflux_far(cells);
                }
                else if (flag_energy == true){
                    cal_force_eflux_near(cells);
                    cal_force_eflux_far(cells);
                }
            }

            const std::vector<Cell>& cells_source = get_cells(source, all_cells);
            for (int l = 0; l < size_targets; l++){

                std::string target = targets[l];
                if (target == source){
                    continue;
                }
                const std::vector<int>& target_atoms = get_atoms(target, gname_iatoms_pairs);
                int target_size = target_atoms.size();
                pairs_near.clear();
                pairs_far.clear();
                pairs_near.resize(target_size);
                pairs_far.resize(target_size);

                for (int m = 0; m < target_size; m++){
                    int num_target = target_atoms[m];
                    pairs_near[m].first = num_target;
                    pairs_far[m].first  = num_target;
                    determine_near_far(num_target, 0, m, cells_source);
                }
                if (flag_heat == true){
                    cal_force_hflux_near(cells_source);
                    cal_force_hflux_far(cells_source);
                }
                else if (flag_energy == true){
                    cal_force_eflux_near(cells_source);
                    cal_force_eflux_far(cells_source);
                }
            }
        }
    };

    // calculate forces and fluxes for bonded atom pairs (to exclude from calculation)
    void cal_bonded_flux(){

        int size_bonded = bonded_pairs.size();

        for (int i = 0; i < size_bonded; i++){

            int num_source = bonded_pairs[i].first;
            int num_target = bonded_pairs[i].second;
            int idx_source = num_source - 1;
            int idx_target = num_target - 1;

            Vector3d crd_source = t_crd.row(idx_source);
            Vector3d crd_target = t_crd.row(idx_target);

            Vector3d rij = crd_source - crd_target;
            Vector3d vi  = t_vel.row(idx_source);
            Vector3d vj  = t_vel.row(idx_target);
            Vector3d vij = vi + vj;

            double r       = sqrt(rij(0) * rij(0) + rij(1) * rij(1) + rij(2) * rij(2));
            double inv_r   = 1.0 / r;
            double inv_r2  = inv_r * inv_r;
            double inv_r3  = inv_r * inv_r2;            // 1/r^3
            double inv_r6  = inv_r3 * inv_r3;           // 1/r^6
            double inv_r8  = inv_r2 * inv_r6;           // 1/r^8
            double inv_r14 = inv_r6 * inv_r8;           // 1/r^14
            
            double charge_i = charges[idx_source];
            double charge_j = charges[idx_target];
            double coulomb  = COULOMB_CONST * charge_i * charge_j * inv_r3;

            int type_source = atom_types[idx_source];
            int type_target = atom_types[idx_target];


            int type_pair = type_source * num_types + type_target;
            double c6  = c6s[type_pair];
            double c12 = c12s[type_pair];
            double vdw = 12.0 * c12 * inv_r14 - 6.0 * c6 * inv_r8;

            Vector3d fij = rij * (coulomb + vdw);

            int igrp = iatom_to_igroup[idx_source];
            int jgrp = iatom_to_igroup[idx_target];

            if (flag_heat == true){
                cal_hflux_near_bonded(fij, vij, rij, igrp, jgrp);
            }
            else if (flag_energy == true){
                cal_eflux_near_bonded(fij, vij, igrp, jgrp);
            }
        }
        if (output_to_err_file == true){
            std::cerr << "count_atom_bonded: " << size_bonded << std::endl;
        }
    };

    // calculate heat flux for bonded atom pairs
    void cal_hflux_near_bonded(Vector3d fij, Vector3d vij, Vector3d rij, int igrp, int jgrp){
        
        Vector3d h_ij = rij * (fij.dot(vij)) * 0.5;
        
        hflux_ij_near[igrp-1][jgrp-1] -= h_ij;
        if (igrp != jgrp){
            hflux_ij_near[jgrp-1][igrp-1] -= h_ij;
        }
    };

    // calculate energy flux for bonded atom pairs
    void cal_eflux_near_bonded(Vector3d fij, Vector3d vij, int igrp, int jgrp){

        double e_ij = fij.dot(vij) * 0.5;
        
        eflux_ij_near(igrp-1, jgrp-1) -= e_ij;
        if (igrp != jgrp){
            eflux_ij_near(jgrp-1, igrp-1) += e_ij;
        }
    };

    // add far and near flux
    void add_flux(){

        if (flag_heat == true){
            for (int i = 0; i < ngrp; i++){
                for (int j = 0; j < ngrp; j++){
                    hflux_ij[i][j] = hflux_ij_far[i][j] + hflux_ij_near[i][j];
                }
            }
        }
        else if (flag_energy == true){
            eflux_ij = eflux_ij_far + eflux_ij_near;
        }
    };

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

public:
    // main function to calculate coulomb flux using treecode
    void cal_coulomb_flux_treecode(const std::vector<All_cell>& all_cells) {
        std::uint64_t t0 = time_now();
        get_all_cells(all_cells);
        std::uint64_t t1 = time_now();
        cal_p();
        std::uint64_t t2 = time_now();
        cal_M2M();
        std::uint64_t t3 = time_now();
        cal_force_and_flux();
        std::uint64_t t4 = time_now();
        cal_bonded_flux();
        std::uint64_t t5 = time_now();
        add_flux();
        std::uint64_t t6 = time_now();
        if (output_to_err_file == true){        
            std::cerr << "get_all_cells time: " << t1 - t0 << std::endl;
            std::cerr << "cal_p time: " << t2 - t1 << std::endl;
            std::cerr << "cal_M2M time: " << t3 - t2 << std::endl;
            std::cerr << "cal_force_and_flux time: " << t4 - t3 << std::endl;
            std::cerr << "cal_bonded_flux time: " << t5 - t4 << std::endl;
            std::cerr << "add_flux time: " << t6 - t5 << std::endl; 
            std::cerr << "total time(cal_p -> add_flux): " << t6 - t1 << std::endl;
            std::cerr << "count_far: "  << count_far << std::endl;
            std::cerr << "count_near: " << count_near << std::endl;
            std::cerr << "ncrit: "  << n_crit << std::endl;
            std::cerr << "theta: "  << theta << std::endl;
            std::cerr << "cutoff: " << cutoff << std::endl;
            std::cerr << "   " << std::endl;
        }
    };

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // get current time in microseconds
    std::uint64_t time_now(){
 
        auto start = std::chrono::system_clock::now();
        auto now = std::chrono::duration_cast<std::chrono::microseconds>(start.time_since_epoch()).count();
        return now;
    };

    // debug function(print all cells)
    void print_all_cells(){
        int size_all_cells = all_cells.size();
        for (int i = 0; i < size_all_cells; i++){
            std::cerr << "group: " << all_cells[i].group << std::endl;
            std::vector<Cell>& cells = all_cells[i].cells;
            int size_cells = cells.size();
            for (int j = 0; j < size_cells; j++){
                std::cerr << "cell: " << j << " nleaf: " << cells[j].nleaf << " leaves: [" ;

                for (size_t k = 0; k < cells[j].leaf.size(); ++k) {
                    std::cerr << cells[j].leaf[k];
                    if (k < cells[j].leaf.size() - 1) {
                        std::cerr << ", ";
                    }
                };
                std::cerr << "]" << std::endl;

                std::cerr << "nchild: " << cells[j].nchild << " child: [" ;
                for (size_t k = 0; k < cells[j].child.size(); ++k) {
                    std::cerr << cells[j].child[k];
                    if (k < cells[j].child.size() - 1) {
                        std::cerr << ", ";
                    }
                }
                std::cerr << "]" << std::endl;
                std::cerr << "parent: " << cells[j].parent << std::endl;
                std::cerr << "rc: " << cells[j].rc.transpose() << std::endl;
                std::cerr << "r: " << cells[j].r << std::endl;
                if (cells[j].multipole(0) != 0){
                    std::cerr << "multipole: " << cells[j].multipole.transpose() << std::endl;
                }
                if (cells[j].nchild != 0 && cells[j].multipole[0] != 0){
                    std::cerr << "error: multipole exists: [";

                    for (size_t k = 0; k < cells[j].leaf.size(); ++k) {
                        std::cerr << cells[j].leaf[k];
                        if (k < cells[j].leaf.size() - 1) {
                            std::cerr << ", ";
                        }
                    };
                    std::cerr << "]" << std::endl;
                }
                std::cerr << "   " << std::endl;
            }
        }
    };
};

// Convert hflux_ij to numpy array
py::array_t<double> hflux_to_numpy(const std::vector<std::vector<Vector3d>>& hflux_ij) {
    size_t ngrp_i = hflux_ij.size();
    size_t ngrp_j = hflux_ij.empty() ? 0 : hflux_ij[0].size();

    // shape: (ngrp_i, ngrp_j, 3)
    std::vector<ssize_t> shape = { static_cast<ssize_t>(ngrp_i),
                                   static_cast<ssize_t>(ngrp_j),
                                   3 };
    std::vector<ssize_t> strides = {
        static_cast<ssize_t>(ngrp_j * 3 * sizeof(double)),
        static_cast<ssize_t>(3 * sizeof(double)),
        static_cast<ssize_t>(sizeof(double))
    };

    // Prepare the data (flat array)
    std::vector<double> buffer;
    buffer.reserve(ngrp_i * ngrp_j * 3);

    for (size_t i = 0; i < ngrp_i; ++i) {
        for (size_t j = 0; j < ngrp_j; ++j) {
            const Vector3d& v = hflux_ij[i][j];
            buffer.push_back(v(0));
            buffer.push_back(v(1));
            buffer.push_back(v(2));
        }
    }

    // Return as numpy array (make a copy to ensure safety)
    return py::array(py::buffer_info(
        buffer.data(),
        sizeof(double),
        py::format_descriptor<double>::format(),
        3,
        shape,
        strides
    )).attr("copy")();
};


PYBIND11_MODULE(lib_flux_treecode, m){
    
    py::class_<cal_treecode>(m, "cal_treecode")
        .def(py::init<>())
        .def("setup", &cal_treecode::setup)
        .def("set_flux", &cal_treecode::set_flux)
        .def("initialize", &cal_treecode::initialize)
        .def("setup_all_cells", &cal_treecode::setup_all_cells)
        .def("cal_coulomb_flux_treecode", &cal_treecode::cal_coulomb_flux_treecode)
        .def("print_all_cells", &cal_treecode::print_all_cells)
        .def_readwrite("natom", &cal_treecode::natom)
        .def_readwrite("n_crit", &cal_treecode::n_crit)
        .def_readwrite("theta", &cal_treecode::theta)
        .def_readwrite("charges", &cal_treecode::charges)
        .def_readwrite("t_crd", &cal_treecode::t_crd)
        .def_readwrite("t_vel", &cal_treecode::t_vel)
        .def_readwrite("bonded_pairs", &cal_treecode::bonded_pairs)
        .def_readwrite("gpair_table", &cal_treecode::gpair_table)
        .def_readwrite("gname_iatoms_pairs", &cal_treecode::gname_iatoms_pairs)
        .def_readwrite("iatom_to_igroup", &cal_treecode::iatom_to_igroup)
        .def_readwrite("all_cells", &cal_treecode::all_cells)
        .def_readwrite("hflux_ij", &cal_treecode::hflux_ij)
        .def_readwrite("eflux_ij", &cal_treecode::eflux_ij)
        ;
    
    
    py::class_<cal_treecode::Cell>(m, "Cell")
        .def(py::init<>())
        .def_readwrite("nleaf", &cal_treecode::Cell::nleaf)
        .def_readwrite("leaf", &cal_treecode::Cell::leaf)
        .def_readwrite("nchild", &cal_treecode::Cell::nchild)
        .def_readwrite("child", &cal_treecode::Cell::child)
        .def_readwrite("parent", &cal_treecode::Cell::parent)
        .def_readwrite("rc", &cal_treecode::Cell::rc)
        .def_readwrite("r", &cal_treecode::Cell::r)
        .def_readwrite("multipole", &cal_treecode::Cell::multipole)
        ;
    
    py::class_<cal_treecode::All_cell>(m, "All_cell")
        .def(py::init<>())
        .def_readwrite("group", &cal_treecode::All_cell::group)
        .def_readwrite("cells", &cal_treecode::All_cell::cells)
        ;

    m.def("hflux_to_numpy", &hflux_to_numpy, "Convert hflux_ij to numpy array");
}