import pytest

import config
from src.ui.identification import check_query_length, parse_upload


def test_query_at_the_limit_is_accepted():
    check_query_length("A" * config.MAX_QUERY_LENGTH_BP)


def test_query_over_the_limit_is_rejected_with_a_clear_message():
    with pytest.raises(ValueError, match="limit is 5,000 bp"):
        check_query_length("A" * (config.MAX_QUERY_LENGTH_BP + 1))


def test_oversized_upload_is_rejected_before_parsing():
    with pytest.raises(ValueError, match="too large"):
        parse_upload(b">a\n" + b"A" * config.MAX_UPLOAD_BYTES, "big.fasta")


def test_upload_with_too_many_records_is_rejected():
    text = "".join(f">r{i}\nACGT\n" for i in range(config.MAX_UPLOAD_RECORDS + 1))
    with pytest.raises(ValueError, match="records"):
        parse_upload(text.encode(), "many.fasta")


def test_a_byte_order_mark_does_not_hide_a_record_from_the_limit():
    text = "".join(f">r{i}\nACGT\n" for i in range(config.MAX_UPLOAD_RECORDS + 1))
    with pytest.raises(ValueError, match="records"):
        parse_upload(text.encode("utf-8-sig"), "bom.fasta")
