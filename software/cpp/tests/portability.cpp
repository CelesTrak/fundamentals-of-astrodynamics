#include "../astPert/astPert/astPert.h"
#include <cassert>
#include <fstream>

int main()
{
    char dec[] = "Dec", sat[] = "Sat", unknown[] = "???";
    assert(MathTimeLib::getIntMonth(dec) == 12);
    assert(MathTimeLib::getIntMonth(unknown) == 13);
    assert(MathTimeLib::getIntDay(sat) == 7);
    assert(MathTimeLib::getIntDay(unknown) == 8);

    iau80data nutation = {};
    EopSpw::iau80in("../../datalib/", nutation);
    assert(nutation.iar80[0][4] == 1);
    assert(nutation.iar80[105][1] == 1);
    assert(nutation.rar80[0][0] < 0.0);

    // GEM 10B input has 16 header lines. Only the valid row should be stored.
    const char *path = "build/gravity-test.dat";
    {
        std::ofstream data(path);
        for (int i = 0; i < 16; ++i)
            data << "header\n";
        data << "2 1, 0.25, -0.125\ninvalid\n2 3, 1, 1\n";
        assert(data.good());
    }
    std::vector<gravityModelData> gravity;
    astPert::initGravityField(path, 'y', gravity);
    std::remove(path);
    assert(gravity.size() == 1 && gravity[0].numrecsobs == 1);
    assert(gravity[0].cNor[2][1] == 0.25 && gravity[0].sNor[2][1] == -0.125);
    return 0;
}
