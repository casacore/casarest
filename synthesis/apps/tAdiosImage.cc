#include <synthesis/Images/ADIOSImage.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv)
{
    int rank = 0;
#ifdef HAVE_MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

    int result = 0;
    std::filesystem::path directory;
    try {
        auto pattern = (std::filesystem::temp_directory_path() / "casarest-adios-XXXXXX").string();
        const char* created = mkdtemp(pattern.data());
        if (!created) {
            throw std::runtime_error("Could not create a test directory");
        }
        directory = created;
        const auto filename = (directory / "image").string();
        const casacore::IPosition shape(2, 4, 4);
        const auto coordinates = casacore::CoordinateUtil::defaultCoords2D();
        const float expected = 1.25f + rank;
        {
            casacore::ADIOSImage<float> image(casacore::TiledShape(shape), coordinates, filename);
            image.put(casacore::Array<float>(shape, expected));
            image.flush();
        }
        {
            casacore::ADIOSImage<float> image(filename);
            if (image.shape() != shape || !casacore::allEQ(image.get(), expected)) {
                throw std::runtime_error("ADIOS image did not round-trip");
            }
        }
    } catch (const std::exception& error) {
        std::cerr << "Rank " << rank << ": " << error.what() << '\n';
        result = 1;
    }
    if (!directory.empty()) {
        std::error_code cleanupError;
        std::filesystem::remove_all(directory, cleanupError);
        if (cleanupError) {
            std::cerr << cleanupError.message() << '\n';
            result = 1;
        }
    }
#ifdef HAVE_MPI
    MPI_Finalize();
#endif
    return result;
}
