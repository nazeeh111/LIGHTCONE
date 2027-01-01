// The exact same C ABI used from Python. Use make swift-test at the repository root.
import LightconeC

struct Response {
    var voltage: Double
    var revision: Int
}

func read(_ state: UnsafeMutableRawPointer, edge: Int32? = nil, accept: Bool = false) -> Response {
    var index = edge ?? 0
    var out = [Double](repeating: 0, count: 8)
    let rc = lc_edit(state, edge == nil ? 0 : 1, &index, accept ? 1 : 0, &out)
    precondition(rc == 0, String(cString: lc_error()))
    return Response(voltage: out[0], revision: Int(out[5]))
}

func experiment() {
    // Complex coefficients use interleaved real and imaginary doubles.
    let op: [Double] = [2, 0, 1, 0, 1, 0, 3, 0]
    let drive: [Double] = [1, 0, 0, 0]
    let sensor: [Double] = [0, 0, 1, 0]
    guard let state = lc_create(2, op, drive, sensor, 4, 1.0) else {
        fatalError(String(cString: lc_error()))
    }
    defer { lc_destroy(state) }
    let trial = read(state, edge: 1)
    precondition(abs(trial.voltage - 5.0 / 3.0) < 1e-13 && trial.revision == 0)
    precondition(read(state).voltage == 2)
    let committed = read(state, edge: 1, accept: true)
    precondition(committed.voltage == trial.voltage && committed.revision == 1)
    let restored = read(state, edge: 1, accept: true)
    precondition(abs(restored.voltage - 2) < 1e-13 && restored.revision == 2)
    print("Voltage after constraining one edge", committed.voltage)
}

experiment()

// P = 4 + X + 2Y, D = 10 with X and Y shifted from [0,1] to [-1,1].
let coefficients: [Double] = [4, 1, 2, 0]
let denominator: [Double] = [10, 0, 0, 0]
let x: [Double] = [0, 0.25, 1, 0.75]
let y: [Double] = [0, 0.5, 1]
var powers = [Double](repeating: 0, count: y.count)
var positions = [Int32](repeating: -1, count: y.count)
let result = lc_spectral_peaks(2, 2, coefficients, denominator, Int32(x.count), x,
                                Int32(y.count), y, &powers, &positions)
precondition(result == 0 && positions == [2, 2, 2])
precondition(powers == [0.3, 0.5, 0.7])
print("Worst reflected power in the example", powers)
