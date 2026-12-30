"""Save your IBM key on this laptop, or check that it works. Uses no chip time.

  python setup_ibm.py --save      first time only (paste the key when asked)
  python setup_ibm.py             list the chips you can use and your time left

Never put the key in a file, a chat, a screenshot or GitHub.
"""
import argparse
from getpass import getpass


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--save", action="store_true")
    parser.add_argument("--profile")
    args = parser.parse_args()
    from qiskit_ibm_runtime import QiskitRuntimeService
    extra = dict(name=args.profile) if args.profile else {}
    if args.save:
        key = getpass("Paste your IBM API key (nothing will show): ").strip()
        crn = input("Paste your instance CRN, or press Enter to skip: ").strip()
        QiskitRuntimeService.save_account(token=key, instance=crn or None,
                                          set_as_default=True, overwrite=True, **extra)
        print("Saved on this laptop.")
    service = QiskitRuntimeService(**extra)
    print("Connected. Chips you can use:")
    for b in service.backends(simulator=False, operational=True):
        print(f"  {b.name:16s} {b.num_qubits} qubits, {b.status().pending_jobs} jobs waiting")
    print("Usage:", service.usage())


if __name__ == "__main__":
    main()
