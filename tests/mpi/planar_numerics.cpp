#include "../../BioFVM/BioFVM_microenvironment.h"
#include "../../BioFVM/BioFVM_solvers.h"
#include "../../BioFVM/BioFVM_MultiCellDS.h"
#include "../../DistPhy/DistPhy_Utils.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace BioFVM;
using namespace DistPhy::mpi;

static void close(double actual, double expected, const char* message)
{
    if (!std::isfinite(actual) || std::abs(actual - expected) > 2e-10 * (1 + std::abs(expected)))
    {
        std::cerr << message << ": " << actual << " != " << expected << '\n';
        std::exit(1);
    }
}

static void ownership()
{
    for (double dz : {0.5, 1.25, 20.0})
        for (int ranks : {1, 2, 3})
        {
            mpi_Environment world{};
            world.size = ranks;
            mpi_Cartesian topology{};
            topology.mpi_dims[0] = topology.mpi_dims[2] = 1;
            topology.mpi_dims[1] = ranks;
            const int nx = 7;
            const double dx = 1.6;
            std::vector<std::vector<double>> positions;
            for (int x = 0; x < nx; ++x)
                positions.push_back({-5.6 + (x + 0.5) * dx, 0, 0});
            mpi_CellPositions cells;
            cells.positions_to_rank_list(positions, -5.6, 5.6, -2.0, 2.0, -dz/2, dz/2,
                                         dx, 1.0, dz, world, topology, 100);
            for (int rank = 0; rank < ranks; ++rank)
            {
                const int first = rank * (nx / ranks) + std::min(rank, nx % ranks);
                const int count = nx / ranks + (rank < nx % ranks);
                close(cells.cell_IDs_all_procs[rank].size(), count, "Ownership count");
                for (int j = 0; j < count; ++j)
                    close(cells.cell_IDs_all_procs[rank][j], 100 + first + j, "Ownership ID");
            }
        }
    mpi_Environment world{};
    world.size = 3;
    mpi_Cartesian topology{};
    topology.mpi_dims[0] = topology.mpi_dims[2] = 1;
    topology.mpi_dims[1] = 3;
    mpi_CellPositions cells;
    // Seven columns split 3/2/2: internal interfaces belong to the right slab.
    std::vector<std::vector<double>> positions = {
        {-4, 0, 0}, {-1-1e-9, 0, 0}, {-1, 0, 0}, {-1+1e-9, 0, 0},
        {1-1e-9, 0, 0}, {1, 0, 0}, {1+1e-9, 0, 0}, {3, 0, 0}};
    for (int repeat = 0; repeat < 2; ++repeat)
    {
        cells.positions_to_rank_list(positions, -4, 3, -2, 2, -0.25, 0.25,
                                     1, 1, 0.5, world, topology, 0);
        const std::vector<std::vector<int>> expected = {{0, 1}, {2, 3, 4}, {5, 6, 7}};
        if (cells.cell_IDs_all_procs != expected)
        { std::cerr << "Incorrect ownership at slab boundaries\n"; std::exit(1); }
    }
}

static void gradient_check(int nx, int ny, int nz, mpi_Environment* world = NULL,
                           mpi_Cartesian* topology = NULL)
{
    Microenvironment m;
    m.resize_densities(2);
    const double dx = 1.0, dy = 2.0, dz = 0.5;
    if (world)
        m.resize_space(0.0, nx*dx, 0.0, ny*dy, 0.0, nz*dz, dx, dy, dz, *world, *topology);
    else
        m.resize_space(0.0, nx*dx, 0.0, ny*dy, 0.0, nz*dz, dx, dy, dz);
    for (int repeat = 1; repeat <= 2; ++repeat)
    {
        for (int n = 0; n < m.number_of_voxels(); ++n)
        {
            const auto& p = m.mesh.voxels[n].center;
            for (int s = 0; s < 2; ++s)
                m.density_vector(n)[s] = repeat * (s+1) * (p[0]*p[0] + 2*p[1] + 3*p[2]);
        }
        if (world) m.compute_all_gradient_vectors(*world, *topology);
        else m.compute_all_gradient_vectors();
        for (int n = 0; n < m.number_of_voxels(); ++n)
        {
            const double x = m.mesh.voxels[n].center[0];
            const int ix = (int)std::floor(x/dx);
            const double gx = nx == 1 ? 0 : ix == 0 ? 2*x+dx : ix == nx-1 ? 2*x-dx : 2*x;
            for (int pass = 0; pass < 2; ++pass)
            {
                if (pass) m.compute_gradient_vector(n); // Lazy computation uses the same prepared MPI planes.
                const auto& g = m.gradient_vector(n);
                for (int s = 0; s < 2; ++s)
                {
                    close(g[s][0], repeat*(s+1)*gx, "Gradient x");
                    close(g[s][1], ny == 1 ? 0 : repeat*(s+1)*2, "Gradient y");
                    close(g[s][2], nz == 1 ? 0 : repeat*(s+1)*3, "Gradient z");
                }
            }
        }
    }
}

static double mode(int i, int nodes)
{ return std::cos(3.14159265358979323846 * (i+0.5) / nodes); }

static void diffusion_check(int nx, int ny, int nz, int substrates, int solver,
                            mpi_Environment* world = NULL, mpi_Cartesian* topology = NULL)
{
    Microenvironment m;
    m.resize_densities(substrates);
    const double dx = 1.0, dy = 2.0, dz = 0.5, dt = 0.05;
    const int sizes[3] = {nx, ny, nz};
    const double spacing[3] = {dx, dy, dz};
    if (world)
        m.resize_space(0.0, nx*dx, 0.0, ny*dy, 0.0, nz*dz, dx, dy, dz, *world, *topology);
    else
        m.resize_space(0.0, nx*dx, 0.0, ny*dy, 0.0, nz*dz, dx, dy, dz);
    for (int s = 0; s < substrates; ++s)
    {
        m.diffusion_coefficients[s] = 0.2 * (s+1);
        m.decay_rates[s] = 0.03 * s;
    }
    for (int n = 0; n < m.number_of_voxels(); ++n)
    {
        const auto& p = m.mesh.voxels[n].center;
        for (int s = 0; s < substrates; ++s)
        {
            double value = 2+s;
            for (int a = 0; a < 3; ++a)
                if (sizes[a] > 1) value += 0.1 * (a+1) * mode((int)std::floor(p[a]/spacing[a]), sizes[a]);
            m.density_vector(n)[s] = value;
        }
    }
    if (world)
    {
        if (solver == 2) m.diffusion_decay_solver_mpi = diffusion_decay_solver__constant_coefficients_LOD_3D_BLOCKING;
        else m.diffusion_decay_solver_mpi = diffusion_decay_solver__constant_coefficients_LOD_3D_AVX256D;
        for (int step = 0; step < 3; ++step) m.simulate_diffusion_decay(dt, *world, *topology);
    }
    else
    {
        if (solver == 0) m.diffusion_decay_solver = diffusion_decay_solver__constant_coefficients_LOD_2D;
        else m.diffusion_decay_solver = diffusion_decay_solver__constant_coefficients_LOD_3D;
        for (int step = 0; step < 3; ++step) m.simulate_diffusion_decay(dt);
    }
    // Each cosine is an eigenvector of the independent Neumann difference operator.
    const int sweeps = solver == 0 ? 2 : 3;
    for (int n = 0; n < m.number_of_voxels(); ++n)
    {
        const auto& p = m.mesh.voxels[n].center;
        for (int s = 0; s < substrates; ++s)
        {
            const double decay = 1 + dt*m.decay_rates[s]/sweeps;
            double expected = (2+s)/std::pow(decay, 3*sweeps);
            for (int a = 0; a < 3; ++a)
            {
                if (sizes[a] == 1) continue;
                const double eigenvalue = 2*(1-std::cos(3.14159265358979323846/sizes[a]));
                const double factor = decay + dt*m.diffusion_coefficients[s]*eigenvalue/(spacing[a]*spacing[a]);
                expected += 0.1*(a+1)*mode((int)std::floor(p[a]/spacing[a]), sizes[a])
                            / (std::pow(factor, 3)*std::pow(decay, 3*(sweeps-1)));
            }
            close(m.density_vector(n)[s], expected, "Diffusion mode");
        }
    }
}

static void gradient_cache()
{
    Microenvironment m;
    m.resize_space(0.0, 3.0, 0.0, 8.0, 0.0, 0.5, 1.0, 2.0, 0.5);
    m.diffusion_coefficients[0] = 0;
    m.decay_rates[0] = 0.3;
    m.diffusion_decay_solver = diffusion_decay_solver__constant_coefficients_LOD_2D;
    for (int n = 0; n < m.number_of_voxels(); ++n)
        m.density_vector(n)[0] = m.mesh.voxels[n].center[0];
    close(m.gradient_vector(0)[0][0], 1, "Initial cached gradient");
    m.simulate_diffusion_decay(1.0);
    close(m.gradient_vector(0)[0][0], 1/std::pow(1.15, 2), "Gradient after diffusion");
    m.resize_space(0.0, 6.0, 0.0, 4.0, 0.0, 0.5, 2.0, 1.0, 0.5);
    for (int n = 0; n < m.number_of_voxels(); ++n)
        m.density_vector(n)[0] = 2*m.mesh.voxels[n].center[0];
    close(m.gradient_vector(0)[0][0], 2, "Gradient after resize");
}

static void export_check(const char* filename, mpi_Environment& world, mpi_Cartesian& topology)
{
    Microenvironment m;
    const int nx = 125;
    m.resize_space(-nx*0.8, nx*0.8, -2.0, 2.0, -0.625, 0.625,
                   1.6, 1.0, 1.25, world, topology);
    add_BioFVM_substrates_to_open_xml_pugi(biofvm_doc, filename, m, world, topology);
    if (world.rank == 0)
    {
        std::istringstream coordinates(biofvm_doc.child("MultiCellDS").child("microenvironment")
            .child("domain").child("mesh").child("x_coordinates").child_value());
        double x;
        int count = 0;
        while (coordinates >> x)
        {
            close(x, -nx*0.8+(count+0.5)*1.6, "Exported x coordinate");
            ++count;
        }
        close(count, nx, "Exported x count");
    }
}

int main(int argc, char** argv)
{
    if (argc == 1 || std::string(argv[1]) == "--serial")
    {
        ownership();
        gradient_check(3, 4, 1);
        gradient_check(1, 3, 1);
        gradient_check(3, 1, 2);
        gradient_cache();
        for (int s : {1, 2, 5})
            for (int solver : {0, 1})
            {
                diffusion_check(3, 4, 1, s, solver);
                diffusion_check(1, 4, 1, s, solver);
                diffusion_check(4, 1, 1, s, solver);
                diffusion_check(1, 1, 1, s, solver);
            }
        diffusion_check(3, 4, 2, 2, 1);
        std::cout << "PASS: fractional ownership, planar/singleton gradients, and rectangular multisubstrate diffusion\n";
        return 0;
    }
    MPI_Init(&argc, &argv);
    mpi_Environment world{};
    world.init_comm = MPI_COMM_WORLD;
    MPI_Comm_rank(MPI_COMM_WORLD, &world.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world.size);
    mpi_Cartesian topology{};
    topology.mpi_dims[0] = topology.mpi_dims[2] = 1;
    topology.mpi_dims[1] = world.size;
    int periods[3] = {0, 0, 0};
    MPI_Cart_create(MPI_COMM_WORLD, 3, topology.mpi_dims, periods, 0, &topology.mpi_cart_comm);
    MPI_Cart_coords(topology.mpi_cart_comm, world.rank, 3, topology.mpi_coords);
    MPI_Cart_shift(topology.mpi_cart_comm, 1, 1, &topology.X_LEFT, &topology.X_RIGHT);
    gradient_check(world.size, 3, 1, &world, &topology);
    gradient_check(2*world.size+1, 4, 1, &world, &topology);
    for (int solver : {2, 3})
        for (int s : {1, 2, 5})
        {
            diffusion_check(2*world.size+1, 4, 1, s, solver, &world, &topology);
            diffusion_check(world.size, 3, 1, s, solver, &world, &topology);
            diffusion_check(2*world.size+1, 1, 1, s, solver, &world, &topology);
            diffusion_check(2*world.size+1, 3, 2, s, solver, &world, &topology);
        }
    if (argc > 2) export_check(argv[2], world, topology);
    if (world.rank == 0) std::cout << "PASS: MPI seam/singleton gradients, blocking/AVX diffusion, and uneven-slab XML\n";
    MPI_Comm_free(&topology.mpi_cart_comm);
    MPI_Finalize();
    return 0;
}
