/*
#############################################################################
# If you use BioFVM in your project, please cite BioFVM and the version     #
# number, such as below:                                                    #
#                                                                           #
# We solved the diffusion equations using BioFVM (Version 1.1.7) [1]        #
#                                                                           #
# [1] A. Ghaffarizadeh, S.H. Friedman, and P. Macklin, BioFVM: an efficient #
#    parallelized diffusive transport solver for 3-D biological simulations,#
#    Bioinformatics 32(8): 1256-8, 2016. DOI: 10.1093/bioinformatics/btv730 #
#                                                                           #
#############################################################################
#                                                                           #
# BSD 3-Clause License (see https://opensource.org/licenses/BSD-3-Clause)   #
#                                                                           #
# Copyright (c) 2015-2017, Paul Macklin and the BioFVM Project              #
# All rights reserved.                                                      #
#                                                                           #
# Redistribution and use in source and binary forms, with or without        #
# modification, are permitted provided that the following conditions are    #
# met:                                                                      #
#                                                                           #
# 1. Redistributions of source code must retain the above copyright notice, #
# this list of conditions and the following disclaimer.                     #
#                                                                           #
# 2. Redistributions in binary form must reproduce the above copyright      #
# notice, this list of conditions and the following disclaimer in the       #
# documentation and/or other materials provided with the distribution.      #
#                                                                           #
# 3. Neither the name of the copyright holder nor the names of its          #
# contributors may be used to endorse or promote products derived from this #
# software without specific prior written permission.                       #
#                                                                           #
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS       #
# "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED #
# TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A           #
# PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER #
# OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,  #
# EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,       #
# PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR        #
# PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF    #
# LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING      #
# NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS        #
# SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.              #
#                                                                           #
#############################################################################
*/

#ifndef __BioFVM_microenvironment_h__
#define __BioFVM_microenvironment_h__

#include "BioFVM_mesh.h"
#include "BioFVM_agent_container.h"
#include "BioFVM_MultiCellDS.h"
#include <utility>

#include "../DistPhy/DistPhy_Environment.h"
#include "../DistPhy/DistPhy_Cartesian.h"

using namespace DistPhy::mpi; 

namespace BioFVM{

/* and now some gradients */ 
typedef std::vector<double> gradient; 

/*! /brief   */

class Basic_Agent; 

class Microenvironment
{
 private:
	friend std::ostream& operator<<(std::ostream& os, const Microenvironment& S);  

	/*! For internal use and accelerations in solvers */ 
	std::vector<double> temporary_density_vectors1; 
	/*! For internal use and accelerations in solvers */ 
	std::vector<double> temporary_density_vectors2; 
	
	/*! for internal use in bulk source/sink solvers */
	std::vector<double> bulk_source_sink_solver_temp1; 
	std::vector<double> bulk_source_sink_solver_temp2; 
	std::vector<double> bulk_source_sink_solver_temp3; 
	bool bulk_source_sink_solver_setup_done; 

	
	int n_subs; //Number of substrates to within the microenvironment

	/*! stores pointer to current density solutions. Access via operator() functions. */ 
	//std::vector< std::vector<double> >* p_density_vectors; 
	
	std::vector< std::vector<gradient> > gradient_vectors; 
	std::vector<char> gradient_vector_computed;
	std::vector<double> gradient_left, gradient_right; 

	
	/*! helpful for solvers -- resize these whenever adding/removing substrates */ 
	std::vector<double> one; 
	std::vector<double> zero; 
	std::vector<double> one_half; 
	std::vector<double> one_third; 
	
	/*! for internal use in diffusion solvers : these make the solvers safe across microenvironments ""*/ 
	std::vector< std::vector<double> > thomas_temp1; 
	std::vector< std::vector<double> > thomas_temp2; 
	std::vector<double> thomas_constant1x; 
	std::vector<double> thomas_constant1y; 
	std::vector<double> thomas_constant1z; 
	std::vector<double> thomas_neg_constant1x; 
	std::vector<double> thomas_neg_constant1y; 
	std::vector<double> thomas_neg_constant1z; 
	bool thomas_setup_done; 
	
	int thomas_j_jump; 
	int thomas_k_jump; 
	std::vector<double> thomas_constant1; 
	std::vector<double> thomas_constant1a; 
	std::vector<double> thomas_constant2;
	std::vector<double> thomas_constant3;
	std::vector<double> thomas_constant3a;
	std::vector< std::vector<double> > thomas_denomx;
	std::vector< std::vector<double> > thomas_cx;
	std::vector< std::vector<double> > thomas_denomy;
	std::vector< std::vector<double> > thomas_cy;
	std::vector< std::vector<double> > thomas_denomz;
	std::vector< std::vector<double> > thomas_cz;
	bool diffusion_solver_setup_done; 
	//BioFVM-B diffusion-decay optimization variables
	bool diffusion_solver_vectorized_setup_done;
	int snd_data_size, snd_data_size_last; //Size of the block message
	int rcv_data_size, rcv_data_size_last;
	//Tridiagonal variables for vectorization
	std::vector<double> gthomas_constant1y;
	std::vector<double> gthomas_constant1, gthomas_constant1a, gthomas_constant2, gthomas_constant3, gthomas_constant3a;
	std::vector<std::vector<double>> gthomas_denomx,gthomas_denomy, gthomas_denomz;
	std::vector<std::vector<double>> gthomas_cx, gthomas_cy, gthomas_cz;
	int gvec_size; 
	bool last_iteration;
	
	
	/*
	std::vector<int> dirichlet_indices; 
	std::vector< std::vector<double> > dirichlet_value_vectors; 
	std::vector<bool> dirichlet_node_map; 
	*/
	std::vector< std::vector<double> > dirichlet_value_vectors; 
	std::vector<bool> dirichlet_activation_vector; 
	
	/*=====================================================================================*/
	/* Gaurav Saxena added this for incorporating individual Dirichlet boundary conditions */
	/*=====================================================================================*/
	
	/* new in Version 1.7.0 -- activation vectors can be specified 
	   on a voxel-by-voxel basis */ 
	   
	std::vector< std::vector<bool> > dirichlet_activation_vectors;
	std::vector<int> dirichlet_voxels;
	std::vector<int> internal_dirichlet_voxels;
	
	/*=====================================================================================*/
	/* 											TILL HERE 																										 */
	/*=====================================================================================*/


		
 public:
	//Diffusion-decay 3D solver blocking parameter
	int granurality;
	int thomas_i_jump; 

	std::vector<double> *p_density_vectors = &temporary_density_vectors1; // Jose
	
	/*! The mesh for the diffusing quantities */ 
	Cartesian_Mesh mesh;
	Agent_Container * agent_container;	
	std::string spatial_units; 
	std::string time_units; 
	std::string name; 

	// diffusing entities 
	std::vector< std::string > density_names; 
	std::vector< std::string > density_units; 
 
	// coefficients 
	std::vector< double > diffusion_coefficients; 
	std::vector< double > decay_rates; 
	
	std::vector< std::vector<double> > supply_target_densities_times_supply_rates; 
	std::vector< std::vector<double> > supply_rates; 
	std::vector< std::vector<double> > uptake_rates; 
	void update_rates( void ); 
	
	Microenvironment(); 
	Microenvironment(std::string name);

/*======================================================================================================*/
/* Let this function pointer remain as it is as MANY things will need to be changed if we change				*/
/* the signature of this pointer i.e. the type of functions it points to.																*/	
/*======================================================================================================*/
			
	void (*diffusion_decay_solver)( Microenvironment&, double);

/*======================================================================================================*/
/* Declared a new function pointer with the suffix "_mpi"	to differentiate it from the pointer above 		*/
/* Make sure this points to the parallel version of 3D Thomas solver EVERYWHERE.												*/	
/*======================================================================================================*/

    void (*diffusion_decay_solver_mpi)(Microenvironment&, double, mpi_Environment&, mpi_Cartesian&);
	//void (*diffusion_decay_solver_mpi)(Microenvironment &, double , int , int , int *, int *, MPI_Comm);	
			
	 
	void (*bulk_supply_rate_function)( Microenvironment* pMicroenvironment, int voxel_index, double* write_destination );
	void (*bulk_supply_target_densities_function)( Microenvironment* pMicroenvironment, int voxel_index, double* write_destination );
	void (*bulk_uptake_rate_function)( Microenvironment* pMicroenvironment, int voxel_index, double* write_destination );
		
	/*! functions to simplify size queries */ 
	
	unsigned int number_of_densities( void ); 
	unsigned int number_of_voxels( void ); 
	unsigned int number_of_voxel_faces( void ); 
	std::pair<double, double> get_subdomain_x_limits( void ) const;

 	
	void auto_choose_diffusion_decay_solver( void ); 
	
	// Only use this on non-Cartesian meshes. It's a fail-safe. 
	void resize_voxels( int new_number_of_voxes ); 
	
	void resize_space( int x_nodes, int y_nodes, int z_nodes ); 
	void resize_space( double x_start, double x_end, double y_start, double y_end, double z_start, double z_end , int x_nodes, int y_nodes, int z_nodes );  
	
  void resize_space( double x_start, double x_end, double y_start, double y_end, double z_start, double z_end , double dx_new , double dy_new , double dz_new ); 
    
  /*============================================================*/
	/* Parallel prototype of function immediately above this line */
  /*============================================================*/
    
    void resize_space( double x_start, double x_end, double y_start, double y_end, double z_start, double z_end , double dx_new , double dy_new , double dz_new, mpi_Environment &world, mpi_Cartesian &cart_topo);
    
	void resize_space_uniform( double x_start, double x_end, double y_start, double y_end, double z_start, double z_end , double dx_new ); 

	void resize_densities( int new_size );  
	void add_density( void ); 
	void add_density( std::string name , std::string units );
	void add_density( std::string name , std::string units, double diffusion_constant, double decay_rate ); 

	void set_density( int index , std::string name , std::string units ); 
	void set_density( int index , std::string name , std::string units , double diffusion_constant , double decay_rate ); 

	int find_density_index( std::string name ); 
	
	int voxel_index( int i, int j, int k ); 
	std::vector<unsigned int> cartesian_indices( int n ); 
	
	int nearest_voxel_index( std::vector<double>& position ); 
	
	/*================================================================*/
  /* Parallel prototype of a new function nearest_voxel_local_index */
  /*================================================================*/
  
	int nearest_voxel_local_index( std::vector<double>& position, mpi_Environment &world, mpi_Cartesian &cart_topo ); 
  
	std::vector<unsigned int> nearest_cartesian_indices( std::vector<double>& position ); 
	Voxel& nearest_voxel( std::vector<double>& position ); 
	Voxel& voxels( int voxel_index );
	double* nearest_density_vector( std::vector<double>& position );  
	double* nearest_density_vector( int voxel_index );  

	/*! access the density vector at  [ X(i),Y(j),Z(k) ] */
	double* operator()( int i, int j, int k ); 
	/*! access the density vector at  [ X(i),Y(j),0 ]  -- helpful for 2-D problems */
	double* operator()( int i, int j );  
	/*! access the density vector at [x,y,z](n) */
	double* operator()( int n );  
	
	std::vector<gradient>& gradient_vector(int i, int j, int k); 
	std::vector<gradient>& gradient_vector(int i, int j ); 
	std::vector<gradient>& gradient_vector(int n );  
	
	std::vector<gradient>& nearest_gradient_vector( std::vector<double>& position ); 

	void compute_all_gradient_vectors( void );
	// Collective MPI call: refresh halo planes before bulk or lazy gradient lookups.
	void compute_all_gradient_vectors( mpi_Environment &world, mpi_Cartesian &cart_topo ); 
	void compute_gradient_vector( int n );  
	void reset_all_gradient_vectors( void ); 
	
	/*! access the density vector at  [ X(i),Y(j),Z(k) ] */
	double* density_vector( int i, int j, int k ); 
	/*! access the density vector at  [ X(i),Y(j),0 ]  -- helpful for 2-D problems */
	double* density_vector( int i, int j ); 
	/*! access the density vector at [x,y,z](n) */
	double* density_vector( int n ); 

	/*! advance the diffusion-decay solver by dt time */
	void simulate_diffusion_decay( double dt ); 
	
	/*================================================================*/
  /* Parallel prototype of a new function simulate_diffusion_decay  */
  /*================================================================*/
	
	void simulate_diffusion_decay( double dt, mpi_Environment &world, mpi_Cartesian &cart_topo ); 
	
	/*! advance the source/sink solver by dt time */
	void simulate_bulk_sources_and_sinks( double dt ); 
	
	// use the supplied list of cells
	void simulate_cell_sources_and_sinks( std::vector<Basic_Agent*>& basic_agent_list , double dt ); 
	// use the global list of cells 
	void simulate_cell_sources_and_sinks( double dt ); 
	
	void display_information( std::ostream& os ); 
	
	void add_dirichlet_node( int voxel_index, std::vector<double>& value ); 
	void update_dirichlet_node( int voxel_index , std::vector<double>& new_value ); 
	void update_dirichlet_node( int voxel_index , int substrate_index , double new_value );
	void remove_dirichlet_node( int voxel_index ); 
	void apply_dirichlet_conditions( void );
	void apply_dirichlet_conditions_fast( void );
	void apply_dirichlet_boundaries_conditions( int rank, int size );
	void add_internal_dirichlet_node( int voxel_index, const std::vector<double>& value,
		const std::vector<bool>& activation );
	void set_internal_substrate_dirichlet_activation( int substrate_index, bool new_value );
	void apply_internal_dirichlet_conditions( void );

	void set_substrate_dirichlet_activation( int substrate_index , bool new_value ); 
	//double get_substrate_dirichlet_activation( int substrate_index ); ---> changed in v1.7 as below (Gaurav Saxena)
	bool get_substrate_dirichlet_activation( int substrate_index );
	
	
	/*=======================================================================*/
	/* Gaurav Saxena added these function prototypes as they are new in v1.7 */
	/*=======================================================================*/
	
	// new functions for finer-grained control of Dirichlet conditions -- 1.7.0
	void set_substrate_dirichlet_activation( int substrate_index , int index, bool new_value );  
	void set_substrate_dirichlet_activation( int index, std::vector<bool>& new_value ); 
	bool get_substrate_dirichlet_activation( int substrate_index, int index ); 
	
	/*=======================================================================*/
	/* 															TILL HERE 															 */
	/*=======================================================================*/

	
	
	bool& is_dirichlet_node( int voxel_index ); 

	friend void diffusion_decay_solver__constant_coefficients_explicit( Microenvironment& S, double dt ); 
	friend void diffusion_decay_solver__constant_coefficients_explicit_uniform_mesh( Microenvironment& S, double dt ); 

	friend void diffusion_decay_solver__constant_coefficients_LOD_3D( Microenvironment& S, double dt );
	
	/*=================================================================================================*/
	/* Parallel friend function for above:
	/*=================================================================================================*/
	
	friend void diffusion_decay_solver__constant_coefficients_LOD_3D( Microenvironment &M, double dt, mpi_Environment &world, mpi_Cartesian &cart_topo);	
	friend void diffusion_decay_solver__constant_coefficients_LOD_3D_BLOCKING(Microenvironment &M, double dt, mpi_Environment &world, mpi_Cartesian &cart_topo);
	friend void diffusion_decay_solver__constant_coefficients_LOD_3D_AVX256D(Microenvironment &M, double dt, mpi_Environment &world, mpi_Cartesian &cart_topo);
	 
	friend void diffusion_decay_solver__constant_coefficients_LOD_2D( Microenvironment& S, double dt ); 
	friend void diffusion_decay_solver__constant_coefficients_LOD_1D( Microenvironment& S, double dt ); 
	
	friend void diffusion_decay_explicit_uniform_rates( Microenvironment& M, double dt );
	
	void write_to_matlab( std::string filename );
	
	/*======================================*/
	/* Parallel prototype of function above */
	/*======================================*/
	
	void write_to_matlab( std::string filename, mpi_Environment &world, mpi_Cartesian &cart_topo ); 

	
	void write_mesh_to_matlab( std::string filename ); // not yet written 
	void write_densities_to_matlab( std::string filename ); // not yet written 
	
	void write_to_xml( std::string xml_filename , std::string data_filename ); // not yet written
	void read_from_matlab( std::string filename ); // not yet written 
	void read_from_xml( std::string filename ); // not yet written 
	void print_densities( std::ostream& os , mpi_Environment &world, mpi_Cartesian &cart_topo);

};

extern void diffusion_decay_solver__constant_coefficients_explicit( Microenvironment& S, double dt ); 
extern void diffusion_decay_solver__constant_coefficients_explicit_uniform_mesh( Microenvironment& S, double dt ); 

extern void diffusion_decay_solver__variable_coefficients_explicit( Microenvironment& S, double dt ); 
extern void diffusion_decay_solver__variable_coefficients_explicit_uniform_mesh( Microenvironment& S, double dt ); 


extern void diffusion_decay_solver__constant_coefficients_LOD_3D_BLOCKING(Microenvironment &M, double dt, int size, int rank, int *coords, int *dims, MPI_Comm mpi_Cart_comm);
extern void diffusion_decay_solver__constant_coefficients_LOD_3D_AVX256D(Microenvironment &M, double dt, int size, int rank, int *coords, int *dims, MPI_Comm mpi_Cart_comm);


extern void diffusion_decay_solver__constant_coefficients_LOD_3D( Microenvironment& S, double dt ); 
extern void diffusion_decay_solver__constant_coefficients_LOD_2D( Microenvironment& S, double dt ); 
extern void diffusion_decay_solver__constant_coefficients_LOD_1D( Microenvironment& S, double dt ); 

extern void diffusion_decay_solver__variable_coefficients_LOD_3D( Microenvironment& S, double dt );

/*=================================================================================================*/
/* Extern declaration of parallel friend function for above:																			 */
/*=================================================================================================*/ 
extern void diffusion_decay_solver__variable_coefficients_LOD_3D( Microenvironment& S, double dt, mpi_Environment &, mpi_Cartesian & );

extern void diffusion_decay_solver__variable_coefficients_LOD_2D( Microenvironment& S, double dt ); 

extern void diffusion_decay_source_sink_solver__constant_coefficients_LOD_3D( Microenvironment& S, double dt );

void zero_function( std::vector<double>& position, std::vector<double>& input , std::vector<double>* destination );
void one_function( std::vector<double>& position, std::vector<double>& input , std::vector<double>* destination );

void zero_function( Microenvironment* pMicroenvironment, int voxel_index, std::vector<double>* write_destination );
void one_function( Microenvironment* pMicroenvironment, int voxel_index, std::vector<double>* write_destination );

//Jose pointer implementation
void zero_function( Microenvironment* pMicroenvironment, int voxel_index, double* write_destination );
void one_function( Microenvironment* pMicroenvironment, int voxel_index,  double* write_destination );

void set_default_microenvironment( Microenvironment* M );
Microenvironment* get_default_microenvironment( void ); 

class Microenvironment_Options
{
 private:
 
 public: 
	Microenvironment* pMicroenvironment;
	std::string name; 
 
	std::string time_units; 
	std::string spatial_units; 
	double dx;
	double dy; 
	double dz; 
	
	bool outer_Dirichlet_conditions; 
	std::vector<double> Dirichlet_condition_vector; 
	std::vector<bool> Dirichlet_activation_vector;
	
	/*=======================================================================================*/
	/* Gaurav Saxena incorporated these from v1.7 for setting individual boundary conditions */ 
	/*=======================================================================================*/
	
	/* new in PhysiCell 1.7.0 to enable setting Dirichlet conditions 
	   on a boundary-by-boundary basis */
	   
	std::vector<bool> Dirichlet_all; 
	
	//std::vector<bool> Dirichlet_interior; 
	std::vector<bool> Dirichlet_xmin; 
	std::vector<bool> Dirichlet_xmax; 
	std::vector<bool> Dirichlet_ymin; 
	std::vector<bool> Dirichlet_ymax; 
	std::vector<bool> Dirichlet_zmin; 
	std::vector<bool> Dirichlet_zmax; 

	std::vector<double> Dirichlet_xmin_values; 
	std::vector<double> Dirichlet_xmax_values; 
	std::vector<double> Dirichlet_ymin_values; 
	std::vector<double> Dirichlet_ymax_values; 
	std::vector<double> Dirichlet_zmin_values; 
	std::vector<double> Dirichlet_zmax_values;
	
	/*========================================*/
	/* 						Till here 									*/ 
	/*========================================*/
	
	std::vector<double> initial_condition_vector; 

	bool initial_condition_from_file_enabled;
	std::string initial_condition_file_type;
	std::string initial_condition_file;
	
	bool simulate_2D; 
	std::vector<double> X_range; 
	std::vector<double> Y_range; 
	std::vector<double> Z_range; 
	
	Microenvironment_Options(); 
	
	bool calculate_gradients; 
	
	bool use_oxygen_as_first_field;
	
	bool track_internalized_substrates_in_each_agent; 	
};

extern Microenvironment_Options default_microenvironment_options; 
extern Microenvironment microenvironment;

void initialize_microenvironment( void ); 

/*===================================================*/
/* Parallel prototype of initialize_microenvironment() */
/*===================================================*/
void initialize_microenvironment( mpi_Environment &world, mpi_Cartesian &cart_topo );

void load_initial_conditions_from_matlab( std::string filename ); //Not done
void load_initial_conditions_from_csv( std::string filename ); //Not done
void get_row_from_substrate_initial_condition_csv(std::vector<int> &voxel_set, const std::string line, const std::vector<int> substrate_indices, const bool header_provided);//not done


};

#endif
