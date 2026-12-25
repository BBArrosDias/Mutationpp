"""Generate disposable Linux/glibc counter sources, from the checkout root."""
from pathlib import Path
from tempfile import mkdtemp

out = Path(mkdtemp(prefix="counts-", dir=".mpp-local"))
source = Path("src/transport")
header = """
extern volatile int stage;
extern volatile unsigned long requests, q11, evaluations, mapped;
"""


def inject(text, marker, code):
    if text.count(marker) != 1:
        raise ValueError(f"Expected one occurrence of {marker!r}")
    return text.replace(marker, code + "\n" + marker)


db = (source / "CollisionDB.cpp").read_text()
db = inject(db, "    // Minimal check on the string argument",
            '    ++requests; if (name == "Q11ij") ++q11;')
(out / "CollisionDB.cpp").write_text(header + db)
group = (source / "CollisionGroup.cpp").read_text()
group = inject(group, "    // Compute non tabulated data",
               "    evaluations += m_integrals.size()-m_table.rows(); mapped += m_size;")
(out / "CollisionGroup.cpp").write_text(header + group)
transport = (source / "Transport.cpp").read_text()
for i, line in enumerate([
    "    ArrayXd qi(ns), Mi(ns);",
    "    MatrixXd G = MatrixXd::Zero(ns+k,ns+k);",
    "        const ArrayXd& nDei = m_collisions.nDei();\n        ArrayXd phi;",
    "    // heavy subsystem",
    "    // add mass constraint",
    "    VectorXd b = VectorXd::Zero(ns+k);",
    "    VectorXd x = G.colPivHouseholderQr().solve(b);",
    "    // Retrieve the solution\n    Map<VectorXd>(p_V, ns)",
], 1):
    transport = inject(transport, line, f"    stage = {i if i < 8 else 0};")
(out / "Transport.cpp").write_text(header + transport)

profile = (Path(__file__).parent / "transport_profile.cpp").read_text()
counters = """
#include <cstddef>
volatile int stage = 0;
volatile unsigned long requests, q11, evaluations, mapped;
volatile unsigned long allocations[8], bytes[8];
extern "C" void* __libc_malloc(std::size_t);
extern "C" void* malloc(std::size_t n) noexcept {
    ++allocations[stage];
    bytes[stage] += n;
    return __libc_malloc(n);
}
"""
probe = """
    for (int task = 0; task < count; ++task) {
        for (int i = 0; i < 10; ++i) evaluate(task,i);
        requests = q11 = evaluations = mapped = 0;
        for (int j = 0; j < 8; ++j) allocations[j] = bytes[j] = 0;
        double checksum = 0.;
        for (int i = 0; i < 10; ++i) checksum += evaluate(task,i);
        unsigned long a[8], b[8];
        for (int j = 0; j < 8; ++j) { a[j] = allocations[j]; b[j] = bytes[j]; }
        std::cout << name << ' ' << (two ? "2T" : "1T") << ' '
                  << (trajectory ? "cycle" : "fixed") << ' ' << tasks[task] << ' '
                  << requests/10. << ' ' << q11/10. << ' ' << evaluations/10.
                  << ' ' << mapped/10. << ' ' << checksum;
        for (int j = 0; j < 8; ++j)
            std::cout << ' ' << a[j]/10. << ' ' << b[j]/10.;
        std::cout << '\\n';
    }
"""
profile = profile[:profile.index("    using Clock")] + probe + profile[profile.index("\n}\n} // namespace"):]
profile = profile.replace("ns_per_call iqr_ns max_abs_drift first_value path_max_flux_ratio",
                          "requests Q11ij evaluations mapped checksum other_n_B qiMi_n_B G_n_B electron_n_B heavy_n_B mass_n_B rhs_n_B QR_n_B")
(out / "probe.cpp").write_text(counters + profile)
# Separate timing build. No malloc hooks or collision overrides.
# Bracket the original QR expression, retaining the original Eigen evaluation.
qr = "    VectorXd x = G.colPivHouseholderQr().solve(b);"
timed = (source / "Transport.cpp").read_text()
timed = inject(timed, qr, "    auto beginQR = std::chrono::steady_clock::now();")
timed = timed.replace(qr, qr + """
    qrTime += std::chrono::duration<double, std::nano>(
        std::chrono::steady_clock::now()-beginQR).count();""", 1)
(out / "Timed.cpp").write_text("#include <chrono>\nextern double qrTime;\n" + timed)
driver = (Path(__file__).parent / "transport_profile.cpp").read_text()
driver = inject(driver, "            const auto start =", "            qrTime = 0.;")
driver = driver.replace("std::chrono::duration<double,std::nano>(elapsed).count()/calls",
                        "qrTime/calls")
driver = driver.replace("ns_per_call iqr_ns", "qr_ns_per_call qr_iqr_ns")
(out / "timer.cpp").write_text("double qrTime;\n" + driver)
print(out)
