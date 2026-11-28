#!/usr/bin/env python3
"""Send stdin as an email from a Santos Dumont login node.

    some_command | sdmail.py -s "subject" you@example.com

Why not /usr/bin/mail?  The login node's sendmail is configured to relay to
127.0.0.1:25 and nothing listens there, so every message is silently deferred
into /var/spool/mqueue, which users cannot read.  `mail` still exits 0.

This talks SMTP straight to the recipient's MX on port 25, which is open from
the login nodes, and sends as <user>@lncc.br.  That matters: lncc.br publishes
    v=spf1 ip4:146.134.0.0/16 ip4:200.130.9.56 ... mx -all
and the login nodes sit inside 146.134.0.0/16, so SPF passes.  Sending as
sdumont.lncc.br instead fails, because that subdomain has no SPF record and
Gmail rejects unauthenticated senders outright (5.7.26).
"""
import argparse, getpass, smtplib, subprocess, sys
from email.message import EmailMessage
from email.utils import formatdate, make_msgid

SENDER_DOMAIN = "lncc.br"


def mx_hosts(domain):
    out = subprocess.run(["nslookup", "-type=MX", domain],
                         capture_output=True, text=True, timeout=20).stdout
    rows = []
    for line in out.splitlines():
        if "mail exchanger" in line:
            pri, host = line.split("mail exchanger =")[1].strip().split(None, 1)
            rows.append((int(pri), host.strip().rstrip(".")))
    return [h for _, h in sorted(rows)]


def main():
    ap = argparse.ArgumentParser(description="email stdin from a SDumont login node")
    ap.add_argument("recipient")
    ap.add_argument("-s", "--subject", default="(no subject)")
    ap.add_argument("-f", "--sender", default=None,
                    help=f"From address (default {getpass.getuser()}@{SENDER_DOMAIN})")
    a = ap.parse_args()

    sender = a.sender or f"{getpass.getuser()}@{SENDER_DOMAIN}"
    body = sys.stdin.read()

    m = EmailMessage()
    m["Subject"] = a.subject
    m["From"] = sender
    m["To"] = a.recipient
    m["Date"] = formatdate(localtime=True)
    m["Message-ID"] = make_msgid(domain=sender.split("@")[1])
    m.set_content(body)

    hosts = mx_hosts(a.recipient.split("@")[1])
    if not hosts:
        sys.exit(f"sdmail: no MX record for {a.recipient.split('@')[1]}")
    last = None
    for h in hosts[:3]:
        try:
            s = smtplib.SMTP(h, 25, timeout=45)
            s.ehlo(sender.split("@")[1])
            s.send_message(m)
            s.quit()
            print(f"sdmail: accepted by {h}")
            return 0
        except Exception as exc:
            last = f"{type(exc).__name__} via {h}: {str(exc)[:200]}"
    sys.exit(f"sdmail: delivery failed. {last}")


if __name__ == "__main__":
    sys.exit(main())
