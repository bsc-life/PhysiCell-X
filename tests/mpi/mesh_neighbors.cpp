#include "../../BioFVM/BioFVM_mesh.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

// Exercise the MPI resize overload without a launcher: it only needs the
// rank/decomposition metadata, so each rank's mesh can be checked in-process.
static void check_mesh(int nx, int ny, int nz, int ranks,
    double dx = 1.0, double dy = 1.0, double dz = 1.0)
{
    for (int rank = 0; rank < ranks; ++rank)
    {
        DistPhy::mpi::mpi_Environment world{};
        world.size = ranks;
        world.rank = rank;
        DistPhy::mpi::mpi_Cartesian topology{};
        topology.mpi_dims[0] = topology.mpi_dims[2] = 1;
        topology.mpi_dims[1] = ranks;
        topology.mpi_coords[1] = rank;

        BioFVM::Cartesian_Mesh mesh;
        mesh.resize(-0.5 * nx * dx, 0.5 * nx * dx,
            -0.5 * ny * dy, 0.5 * ny * dy,
            -0.5 * nz * dz, 0.5 * nz * dz, dx, dy, dz, world, topology);

        // Rebuilding must replace, rather than append to, the Moore lists.
        mesh.create_moore_neighborhood(world, topology);

        const int local_nx = nx / ranks + (rank < nx % ranks ? 1 : 0);
        const int first_x = rank * (nx / ranks) + std::min(rank, nx % ranks);
        if (mesh.voxels.size() != static_cast<std::size_t>(local_nx * ny * nz))
        { std::cerr << "Unexpected mesh size\n"; std::exit(1); }

        for (std::size_t n = 0; n < mesh.voxels.size(); ++n)
        {
            const int x = first_x + n / (ny * nz);
            const int y = (n / nz) % ny;
            const int z = n % nz;
            if (mesh.voxels[n].global_mesh_index != (x * ny + y) * nz + z)
            { std::cerr << "Incorrect global voxel ID\n"; std::exit(1); }
            std::vector<int> expected_local, expected_global;
            // Independent geometric oracle: enumerate all face-adjacent global
            // voxels, then retain the locally owned ones for the local list.
            for (int xx = std::max(0, x - 1); xx <= std::min(nx - 1, x + 1); ++xx)
                for (int yy = std::max(0, y - 1); yy <= std::min(ny - 1, y + 1); ++yy)
                    for (int zz = std::max(0, z - 1); zz <= std::min(nz - 1, z + 1); ++zz)
                    {
                        if (std::abs(xx - x) + std::abs(yy - y) + std::abs(zz - z) != 1)
                        { continue; }
                        expected_global.push_back((xx * ny + yy) * nz + zz);
                        if (xx >= first_x && xx < first_x + local_nx)
                        { expected_local.push_back(((xx - first_x) * ny + yy) * nz + zz); }
                    }

            auto local = mesh.connected_voxel_indices[n];
            auto global = mesh.connected_voxel_global_indices[n];
            std::sort(local.begin(), local.end());
            std::sort(global.begin(), global.end());
            if (local != expected_local || global != expected_global)
            {
                std::cerr << "Incorrect neighbors: mesh " << nx << 'x' << ny << 'x' << nz
                          << ", ranks " << ranks << ", rank " << rank << ", voxel " << n << '\n';
                std::exit(1);
            }
        }

        for (int y = 0; y < ny; ++y)
            for (int z = 0; z < nz; ++z)
                for (int side : {-1, 1})
                {
                    std::vector<int> expected;
                    const int remote_x = side < 0 ? first_x - 1 : first_x + local_nx;
                    if (remote_x >= 0 && remote_x < nx)
                        for (int yy = std::max(0, y - 1); yy <= std::min(ny - 1, y + 1); ++yy)
                            for (int zz = std::max(0, z - 1); zz <= std::min(nz - 1, z + 1); ++zz)
                                expected.push_back((remote_x * ny + yy) * nz + zz);
                    auto actual = side < 0 ? mesh.moore_connected_voxel_global_indices_left[y * nz + z]
                                           : mesh.moore_connected_voxel_global_indices_right[y * nz + z];
                    std::sort(actual.begin(), actual.end());
                    if (actual != expected)
                    { std::cerr << "Incorrect remote Moore neighbors\n"; std::exit(1); }
                }
    }
}

int main()
{
    // The reported consortium mesh: 125 X voxels split into 63 and 62 slabs.
    check_mesh(125, 125, 1, 2, 1.6, 1.6, 1.25);
    for (int ranks : {1, 2, 3})
    {
        check_mesh(7, 5, 3, ranks);
        check_mesh(7, 5, 1, ranks);
        check_mesh(7, 1, 3, ranks);
        check_mesh(7, 1, 1, ranks);
        check_mesh(ranks, 3, 2, ranks); // One local X voxel, including an interior rank.
        check_mesh(ranks, 1, 1, ranks);
    }
    try
    {
        check_mesh(1, 3, 1, 2);
        std::cerr << "Empty MPI slabs were accepted\n";
        return 1;
    }
    catch (const std::invalid_argument&) {}
    std::cout << "PASS: MPI face and Moore neighbors, singleton axes, uneven partitions, and empty-slab rejection\n";
}
