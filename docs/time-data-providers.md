# Time data providers

Times remains header-only and dependency-free. A TimeContext owns shared pointers
to const provider interfaces. Use immutable provider implementations to ensure
reproducibility; replacing a context does not modify existing TimePoints.

```cpp
#include <fstream>
#include "time_scales.hpp"

std::ifstream leap_file("Leap_Second.dat");
std::ifstream eop_file("finals2000A.all");
ts::TimeContext context{
    std::make_shared<ts::TabulatedLeapSecondProvider>(
        ts::TabulatedLeapSecondProvider::from_iers(leap_file)),
    std::make_shared<ts::TabulatedEarthOrientationProvider>(
        ts::TabulatedEarthOrientationProvider::from_finals2000a(eop_file))
};
auto t = ts::TimePoint::from_calendar_utc({2024,1,1},context);
auto next = t + ts::DeltaTime::from_days(1);
double dut1 = next.dut1();
```

The leap file uses IERS MJD/day/month/year/TAI-UTC rows. The EOP reader uses
finals2000A MJD and UT1-UTC fixed columns; it does not load polar motion,
celestial pole offsets, uncertainty or prediction flags. Missing DUT1 fields
are skipped. Interpolation is linear in UT1-TAI on a continuous TAI axis,
then converted to DUT1 at the requested epoch. This avoids smoothing the
one-second UTC discontinuity. Interpolation across missing days is allowed;
outside the EOP coverage an exception is thrown.

Without a context the built-in leap table and explicit constant DUT1 retain
the existing API. set_dut1 removes the EOP provider from that TimePoint only.
UTC before 1972 is unsupported. The last leap offset is extrapolated; file
expiration metadata is not enforced. Applications must update their own
snapshots and verify coverage. No automatic downloads or mutable global state.

Context-aware factories are provided for UTC calendar, UTC JD/MJD, TAI JD
and TT JD. ISO parsing and TDB observer corrections remain separate work.
Tests use synthetic data; validation against real IERS datasets and ERFA
is still required. 
