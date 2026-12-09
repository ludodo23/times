#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/catch_approx.hpp>

#include "time_scales.hpp"

using namespace ts;
using Catch::Matchers::WithinAbs;


static constexpr double EPS = 1e-12;

TEST_CASE("JulianDate normalization", "[jd]")
{
    JulianDate jd {2451545.0, 1.25};

    auto n = jd.normalized();

    REQUIRE(n.jd1 == Catch::Approx(2451546.0));
    REQUIRE(n.jd2 == Catch::Approx(0.25));
}

TEST_CASE("JulianDate subtraction preserves precision", "[jd]")
{
    JulianDate a {2451545.0, 1e-9};
    JulianDate b {2451545.0, 0.0};

    double d = a - b;

    REQUIRE(d == Catch::Approx(1e-9));
}

TEST_CASE("Calendar to JD J2000", "[calendar]")
{
    auto jd = calendar_to_jd(2000, 1, 1, 12, 0, 0.0);

    REQUIRE(jd.total() == Catch::Approx(2451545.0).epsilon(1e-15));
}

TEST_CASE("JD to calendar J2000", "[calendar]")
{
    auto cal = jd_to_calendar(JulianDate{2451545.0, 0.0});

    REQUIRE(cal.year == 2000);
    REQUIRE(cal.month == 1);
    REQUIRE(cal.day == 1);

    REQUIRE(cal.hour == 12);
    REQUIRE(cal.minute == 0);

    REQUIRE(cal.second == Catch::Approx(0.0));
}

TEST_CASE("Modified Julian Date conversion", "[mjd]")
{
    JulianDate jd {2451545.0, 0.0};

    auto mjd = jd_to_mjd(jd);

    REQUIRE(mjd.total() == Catch::Approx(51544.5));
}

TEST_CASE("MJD roundtrip", "[mjd]")
{
    JulianDate jd {2455197.5, 0.123456789};

    auto mjd = jd_to_mjd(jd);
    auto back = mjd_to_jd(mjd);

    REQUIRE(back.total() == Catch::Approx(jd.total()).epsilon(1e-15));
}

TEST_CASE("UTC to TAI", "[utc][tai]")
{
    JulianDate utc = calendar_to_jd(2017, 1, 1, 0, 0, 0);

    auto tai = utc_to_tai(utc);

    double dt = (tai - utc) * SEC_PER_DAY;

    REQUIRE(dt == Catch::Approx(37.0).margin(1e-9));
}

TEST_CASE("TAI to TT", "[tai][tt]")
{
    JulianDate tai {2457754.5, 0.0};

    auto tt = tai_to_tt(tai);

    double dt = (tt - tai) * SEC_PER_DAY;

    REQUIRE(dt == Catch::Approx(32.184).margin(1e-12));
}

TEST_CASE("UTC -> TAI -> UTC roundtrip", "[roundtrip]")
{
    JulianDate utc = calendar_to_jd(2024, 5, 1, 12, 30, 15.0);

    auto tai = utc_to_tai(utc);
    auto back = tai_to_utc(tai);

    REQUIRE(back.total() == Catch::Approx(utc.total()).epsilon(1e-14));
}

TEST_CASE("TT to TCG monotonicity", "[tcg]")
{
    JulianDate tt1 = calendar_to_jd(2024, 1, 1, 0, 0, 0);
    JulianDate tt2 = calendar_to_jd(2034, 1, 1, 0, 0, 0);

    auto tcg1 = tt_to_tcg(tt1);
    auto tcg2 = tt_to_tcg(tt2);

    REQUIRE(tcg2.total() > tcg1.total());
}

TEST_CASE("TDB minus TT stays small", "[tdb]")
{
    JulianDate tt = calendar_to_jd(2025, 1, 1, 0, 0, 0);

    double delta = tdb_minus_tt(tt);

    REQUIRE(std::abs(delta) < 0.002);
}

TEST_CASE("Leap second boundary", "[leapsecond]")
{
    auto before = calendar_to_jd(CalendarDate(2016, 12, 31, 23, 59, 59.0));
    auto after  = calendar_to_jd(CalendarDate(2017, 1, 1, 0, 0, 0.0));

    REQUIRE(after.total() > before.total());
}

TEST_CASE("High precision fractional seconds", "[precision]")
{
    auto jd = calendar_to_jd(CalendarDate(
        2024,
        1,
        1,
        0,
        0,
        0.123456789
    ));

    auto cal = jd_to_calendar(jd);

    REQUIRE(cal.second == Catch::Approx(0.123456789).epsilon(1e-12));
}
TEST_CASE("Split JD retains ten nanoseconds", "[precision]") {
    JulianDate a{2451545.,0.};
    auto b=a.add_seconds(1e-8).normalized();
    CHECK_THAT(b.diff_seconds(a),WithinAbs(1e-8,1e-11));
    auto c=calendar_to_jd(2000,1,1,12,0,1e-8);
    CHECK_THAT(c.diff_seconds(a),WithinAbs(1e-8,2e-11));
    CHECK_THAT(jd_to_calendar(c).second,WithinAbs(1e-8,2e-11));
    CHECK_THAT(JulianDate(2451544.5,0.).day_fraction(),WithinAbs(0.,1e-15));
}

TEST_CASE("TAI arithmetic across positive leap second", "[utc][tai]") {
    auto a=TimePoint::from_calendar_utc({2016,12,31,23,59,59.});
    auto b=TimePoint::from_calendar_utc({2016,12,31,23,59,60.});
    auto c=TimePoint::from_calendar_utc({2017,1,1,0,0,0.});
    CHECK_THAT((c-a).seconds(),WithinAbs(2.,1e-9));
    CHECK_THAT((b-a).seconds(),WithinAbs(1.,1e-9));
    CHECK_THAT((a+DeltaTime::from_seconds(1)-b).seconds(),WithinAbs(0.,1e-9));
    CHECK_THAT((c-DeltaTime::from_seconds(1)-b).seconds(),WithinAbs(0.,1e-9));
    auto leap=b.calendar_utc();
    CHECK(leap.day==31);
    CHECK(leap.hour==23);
    CHECK(leap.minute==59);
    CHECK_THAT(leap.second,WithinAbs(60.,1e-9));
    auto round=TimePoint::from_jd_utc(b.utc());
    CHECK_THAT((round-b).seconds(),WithinAbs(0.,1e-9));
    CHECK_THROWS(TimePoint::from_calendar_utc({2016,12,30,23,59,60.}));
    CHECK_THROWS(TimePoint::from_calendar_utc({1971,12,31,23,59,59.}));
}

TEST_CASE("External leap-second snapshot and epoch-dependent DUT1", "[providers]") {
    std::istringstream input("# Synthetic IERS table\n57753 31 12 2016 36\n57754 1 1 2017 37\n");
    auto leaps=std::make_shared<TabulatedLeapSecondProvider>(
        TabulatedLeapSecondProvider::from_iers(input));
    auto eop=std::make_shared<TabulatedEarthOrientationProvider>(
        std::vector<std::pair<double,double>>{{57753,-0.4},{57754,0.5},{57755,0.4}});
    TimeContext context{leaps,eop};
    auto start=TimePoint::from_calendar_utc({2016,12,31},context);
    auto middle=start+DeltaTime::from_seconds(43200.5);
    auto end=start+DeltaTime::from_seconds(86401.);
    CHECK_THAT(start.dut1(),WithinAbs(-0.4,1e-10));
    CHECK_THAT(middle.dut1(),WithinAbs(-0.45,1e-10));
    CHECK_THAT(end.dut1(),WithinAbs(0.5,1e-10));
    auto leap=end-DeltaTime::from_seconds(1.);
    CHECK_THAT(leap.calendar_utc().second,WithinAbs(60.,1e-9));
    CHECK_THAT((end-leap).seconds(),WithinAbs(1.,1e-9));
    CHECK_THROWS((end+DeltaTime::from_days(2)).dut1());
    middle.set_dut1(0.1);
    CHECK_THAT(middle.dut1(),WithinAbs(0.1,1e-12));
}

TEST_CASE("Synthetic future leap second uses selected snapshot", "[providers]") {
    auto leaps=std::make_shared<TabulatedLeapSecondProvider>(
        std::vector<std::pair<double,double>>{{57754,37},{60000,38}});
    TimeContext context{leaps,{}};
    auto midnight=TimePoint::from_jd_utc(mjd_to_jd({60000.,0.}),context);
    auto leap=midnight-DeltaTime::from_seconds(1.);
    CHECK_THAT(leap.calendar_utc().second,WithinAbs(60.,1e-9));
    CHECK_THAT(midnight.tai().diff_seconds(mjd_to_jd({60000.,0.})),WithinAbs(38.,1e-9));
    CHECK_THAT(TimePoint::from_mjd_utc(60000.).tai().diff_seconds(mjd_to_jd({60000.,0.})),WithinAbs(37.,1e-9));
}

TEST_CASE("IERS finals2000A DUT1 parsing", "[providers]") {
    std::string line(68,' ');
    line.replace(7,8,"57754.00");
    line.replace(58,10," 0.5000000");
    std::istringstream input(line+"\n");
    auto eop=TabulatedEarthOrientationProvider::from_finals2000a(input);
    auto t=TimePoint::from_mjd_utc(57754.);
    CHECK_THAT(eop.dut1(t.tai(),default_leap_seconds()),WithinAbs(0.5,1e-12));
    CHECK_THROWS(TabulatedLeapSecondProvider({{57754,37},{57755,40}}));
    CHECK_THROWS(TabulatedEarthOrientationProvider({{57754,0.5},{57754,0.4}}));
}

TEST_CASE("Strict Gregorian calendar validation", "[calendar][validation]") {
    CHECK_NOTHROW(calendar_to_jd(2000,2,29));
    CHECK_THROWS(calendar_to_jd(1900,2,29));
    CHECK_THROWS(calendar_to_jd(2024,4,31));
    CHECK_THROWS(calendar_to_jd(2024,1,1,24));
    CHECK_THROWS(calendar_to_jd(2024,1,1,0,60));
    CHECK_THROWS(calendar_to_jd(2024,1,1,0,0,60));
    CHECK_THROWS(calendar_to_jd(2024,1,1,0,0,std::numeric_limits<double>::quiet_NaN()));
    CHECK_THROWS(TimePoint::from_jd_tai({std::numeric_limits<double>::infinity(),0.}));
}

TEST_CASE("Strict ISO timestamps and offsets", "[iso]") {
    auto utc=TimePoint::from_iso_utc("2024-01-01T00:00:00.123456789Z");
    auto east=TimePoint::from_iso_utc("2024-01-01T01:00:00.123456789+01:00");
    auto west=TimePoint::from_iso_utc("2023-12-31T19:00:00.123456789-05:00");
    CHECK_THAT((east-utc).seconds(),WithinAbs(0.,1e-9));
    CHECK_THAT((west-utc).seconds(),WithinAbs(0.,1e-9));
    CHECK(utc.to_iso_utc()=="2024-01-01T00:00:00.123456789Z");
    CHECK(utc.to_iso_utc(3)=="2024-01-01T00:00:00.123Z");
    for(auto invalid: {"2024/01/01T00:00:00","2024-02-30T00:00:00Z",
        "2024-01-01T00:00:00.Z","2024-01-01T00:00:00Zjunk",
        "2024-01-01T00:00:00+24:00","2024-01-01T00:00:00+01:60",
        "2024-01-01T00:00:NaN","2024-01-01T00:00:00.1234567890Z",
        "2024-01-01T00:00:60Z","2024-01-01T00:00:00e2"})
        CHECK_THROWS(TimePoint::from_iso_utc(invalid));
}

TEST_CASE("ISO leap labels and rounding carry", "[iso][leapsecond]") {
    auto leap=TimePoint::from_iso_utc("2016-12-31T23:59:60.25Z");
    auto local=TimePoint::from_iso_utc("2017-01-01T00:59:60.25+01:00");
    CHECK_THAT((local-leap).seconds(),WithinAbs(0.,1e-9));
    CHECK(leap.to_iso_utc(2)=="2016-12-31T23:59:60.25Z");
    CHECK(TimePoint::from_iso_utc("2016-12-31T23:59:59.9996Z").to_iso_utc(3)
          =="2016-12-31T23:59:60.000Z");
    CHECK(TimePoint::from_iso_utc("2016-12-31T23:59:60.9996Z").to_iso_utc(3)
          =="2017-01-01T00:00:00.000Z");
    CHECK(TimePoint::from_iso_utc("2024-02-29T23:59:59.9996Z").to_iso_utc(3)
          =="2024-03-01T00:00:00.000Z");
    auto provider=std::make_shared<TabulatedLeapSecondProvider>(
        std::vector<std::pair<double,double>>{{57754,37},{60000,38}});
    TimeContext context{provider,{}};
    auto date=jd_to_calendar(mjd_to_jd({59999.,0.}));
    auto t=TimePoint::from_calendar_utc({date.year,date.month,date.day,23,59,60.},context);
    CHECK_THAT((TimePoint::from_iso_utc(t.to_iso_utc(3),context)-t).seconds(),WithinAbs(0.,1e-9));
}
